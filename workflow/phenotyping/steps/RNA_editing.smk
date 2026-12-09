rule query_editing_level:
    input:
        edit_sites = edit_sites_bed,
        ref_genome = ref_genome,
        bam = interm_dir / 'star_out' / '{sample_id}.Aligned.sortedByCoord.out.bam',
    output:
        levels = interm_dir / 'RNA_editing' / 'edit_levels' / '{sample_id}.rnaeditlevel.tsv.gz',
    params:
        edit_levels_dir = str(interm_dir / 'RNA_editing' / 'edit_levels'),
    resources:
        runtime = '8h',
    shell:
        """
        mkdir -p {params.edit_levels_dir}
        python3 {pantry_scripts:q}/RNA_editing/query_editing_level.py \
            --edit_sites {input.edit_sites} \
            --ref {input.ref_genome} \
            --bam {input.bam} \
            --output {output.levels}
        """

rule shared_sample_sites:
    input:
        levels = lambda w: sample_inputs(interm_dir / 'RNA_editing' / 'edit_levels' / '{sample_id}.rnaeditlevel.tsv.gz', w.dataset),
        samples = dataset_samples_file,
    output:
        matrix = interm_dir / 'RNA_editing' / 'edit_site_matrix.tsv',
    params:
        edit_levels_dir = str(interm_dir / 'RNA_editing' / 'edit_levels'),
        min_cov = edit_sites_min_coverage,
        min_sam = edit_sites_min_samples,
    shell:
        """
        python3 {pantry_scripts:q}/RNA_editing/shared_samples_sites_matrix.py \
            --path_to_edit_files {params.edit_levels_dir} \
            --samples_file {input.samples} \
            --output_file {output.matrix} \
            --min_coverage {params.min_cov} \
            --min_samples {params.min_sam}
        """

rule map_edit_sites_to_genes:
    localrule: True
    input:
        edit_sites = edit_sites_bed,
        ref_anno = ref_anno,
    output:
        tsv = ref_dir / 'edit_sites_to_genes.tsv',
    shell:
        """
        python3 {pantry_scripts:q}/RNA_editing/map_edit_sites_to_genes.py {input.edit_sites} {input.ref_anno} {output.tsv}
        """

rule prepare_RNA_editing_phenotypes:
    localrule: True
    input:
        matrix = interm_dir / 'RNA_editing' / 'edit_site_matrix.tsv',
        edit_sites_to_genes = ref_dir / 'edit_sites_to_genes.tsv',
    output:
        matrix = interm_dir / 'RNA_editing' / 'phenotype_matrix.tsv',
        site_map = output_dir / 'RNA_editing.site_to_phenotype.tsv',
    params:
        cluster = '--cluster' if edit_sites_cluster else '',
        correlation_threshold = edit_sites_correlation_threshold,
    shell:
        """
        python3 {pantry_scripts:q}/RNA_editing/prepare_rna_editing_phenotypes.py \
            --edit-matrix {input.matrix} \
            --site-to-gene {input.edit_sites_to_genes} \
            --output-matrix {output.matrix} \
            --output-site-map {output.site_map} \
            --correlation-threshold {params.correlation_threshold} \
            {params.cluster}
        """

rule assemble_RNA_editing_bed:
    """Convert RNA editing matrix into BED file"""
    input:
        matrix = interm_dir / 'RNA_editing' / 'phenotype_matrix.tsv',
        ref_anno = ref_anno,
    output:
        bed = output_dir / 'unnorm' / 'RNA_editing.bed',
    params:
        unnorm_dir = str(output_dir / 'unnorm'),
    resources:
        mem_mb = 32000,
    shell:
        """
        mkdir -p {params.unnorm_dir}
        python3 {pantry_scripts:q}/assemble_bed.py rna-editing \
            --input {input.matrix} \
            --ref-anno {input.ref_anno} \
            --output {output.bed}
        """

rule normalize_RNA_editing:
    """Quantile-normalize values for QTL mapping"""
    input:
        bed = output_dir / 'unnorm' / 'RNA_editing.bed',
        samples = dataset_samples_file,
    output:
        output_dir / 'RNA_editing.bed.gz',
    params:
        bed = str(output_dir / 'RNA_editing.bed'),
    shell:
        """
        python3 {pantry_scripts:q}/normalize_phenotypes.py \
            --input {input.bed} \
            --samples {input.samples} \
            --output {params.bed}
        bgzip {params.bed}
        """

rule pheno_groups_RNA_editing:
    """Group phenotypes by gene for tensorQTL"""
    localrule: True
    input:
        output_dir / 'RNA_editing.bed.gz',
    output:
        output_dir / 'RNA_editing.phenotype_groups.txt',
    shell:
        """
        zcat < {input} \
            | tail -n +2 \
            | cut -f4 \
            | awk '{{ g=$1; sub(/__.*$/, "", g); print $1 "\t" g }}' \
            > {output}
        """
