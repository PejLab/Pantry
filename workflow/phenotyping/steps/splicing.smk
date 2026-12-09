rule regtools_junctions:
    """Run regtools junctions for LeafCutter"""
    input:
        bam = interm_dir / 'bam' / '{sample_id}.bam',
        bai = interm_dir / 'bam' / '{sample_id}.bam.bai',
    output:
        interm_dir / 'splicing' / '{sample_id}.junc'
    params:
        splice_dir = str(interm_dir / 'splicing'),
        min_anchor_len = 8,
        min_intron_len = 50,
        max_intron_len = 500000,
        strandedness = "XS",
    shell:
        """
        mkdir -p {params.splice_dir}
        regtools junctions extract \
            -a {params.min_anchor_len} \
            -m {params.min_intron_len} \
            -M {params.max_intron_len} \
            -s {params.strandedness} \
            -o {output} \
            {input.bam}
        """

rule cluster_junctions:
    """Cluster splice junctions with common boundaries"""
    input:
        cluster = lambda w: shared_splicing_input(w, 'leafcutter_refined'),
        junctions = lambda w: sample_inputs(interm_dir / 'splicing' / '{sample_id}.junc', w.dataset),
    output:
        interm_dir / 'splicing' / 'leafcutter_perind_numers.counts.gz',
    params:
        cluster_arg = lambda w, input: ['--cluster', str(input.cluster)] if input.cluster else [],
        juncfile_list = str(interm_dir / 'splicing' / 'juncfiles.txt'),
        splice_dir = str(interm_dir / 'splicing'),
        max_intron_len = 100000,
        min_clust_reads = 30,
        min_clust_ratio = 0.001,
    shell:
        """
        printf '%s\\n' {input.junctions:q} > {params.juncfile_list:q}
        python3 {pantry_scripts:q}/leafcutter_cluster_regtools_py3.py \
            --juncfiles {params.juncfile_list} \
            --rundir {params.splice_dir} \
            --maxintronlen {params.max_intron_len} \
            --minclureads {params.min_clust_reads} \
            --mincluratio {params.min_clust_ratio} {params.cluster_arg:q}
        """

rule assemble_splicing_bed:
    """Convert leafcutter output into splicing BED file"""
    input:
        genes = lambda w: shared_splicing_input(w, 'cluster_genes.tsv'),
        counts = interm_dir / 'splicing' / 'leafcutter_perind_numers.counts.gz',
        ref_anno = ref_anno,
    output:
        bed = output_dir / 'unnorm' / 'splicing.bed',
    params:
        genes_arg = lambda w, input: ['--cluster-genes', str(input.genes)] if input.genes else [],
        unnorm_dir = str(output_dir / 'unnorm'),
    resources:
        mem_mb = 32000,
    shell:
        """
        mkdir -p {params.unnorm_dir}
        python3 {pantry_scripts:q}/assemble_bed.py splicing \
            --input {input.counts} {params.genes_arg:q} \
            --ref-anno {input.ref_anno} \
            --output {output.bed}
        """

rule normalize_splicing:
    """Quantile-normalize values for QTL mapping"""
    input:
        bed = output_dir / 'unnorm' / 'splicing.bed',
        samples = dataset_samples_file,
    output:
        output_dir / 'splicing.bed.gz',
    params:
        bed = str(output_dir / 'splicing.bed'),
    resources:
        mem_mb = 32000,
    shell:
        """
        python3 {pantry_scripts:q}/normalize_phenotypes.py \
            --input {input.bed} \
            --samples {input.samples} \
            --output {params.bed}
        bgzip {params.bed}
        """

rule pheno_groups_splicing:
    """Group phenotypes by gene for tensorQTL"""
    localrule: True
    input:
        output_dir / 'splicing.bed.gz',
    output:
        output_dir / 'splicing.phenotype_groups.txt',
    shell:
        """
        zcat < {input} \
            | tail -n +2 \
            | cut -f4 \
            | awk '{{ g=$1; sub(/__.*$/, "", g); print $1 "\t" g }}' \
            > {output}
        """
