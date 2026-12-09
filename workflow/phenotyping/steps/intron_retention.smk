from math import ceil

majiq_dir = interm_dir / 'intron_retention'
majiq_build_dir = majiq_dir / 'build'
majiq_psicov_dir = majiq_dir / 'psicov'
majiq_params = modality_groups['intron_retention']
majiq_annotation_gff3 = Path(majiq_params['annotation_gff3']).expanduser() if 'annotation_gff3' in majiq_params else ref_dir / 'majiq' / 'annotation.gff3'
majiq_license = Path(majiq_params.get('license', pantry_scripts / 'intron_retention/majiq_license_academic_official.lic')).expanduser()
majiq_threads = majiq_params.get('threads', 8)
majiq_psicov_batch_size = majiq_params.get('psicov_batch_size', 25)
majiq_min_experiments = majiq_params.get('min_experiments', 0.01)
def majiq_batch_samples(wildcards):
    start = int(wildcards.batch) * majiq_psicov_batch_size
    return phenotyping_data[wildcards.dataset]['samples'][start : start + majiq_psicov_batch_size]


def majiq_batch_sj(wildcards):
    # MAJIQ names junction coverage after the resolved BAM.
    intermediate = Path(str(interm_dir).format(dataset=wildcards.dataset))
    return [intermediate / 'intron_retention/build' / f"{(intermediate / 'bam' / f'{sample}.bam').resolve().stem}.sj"
            for sample in majiq_batch_samples(wildcards)]


def majiq_batch_prefixes(wildcards):
    return ' '.join(majiq_batch_samples(wildcards))


def majiq_psicov_inputs(wildcards):
    batches = ceil(len(phenotyping_data[wildcards.dataset]['samples']) / majiq_psicov_batch_size)
    return expand(majiq_psicov_dir / 'batch_{batch}.psicov.zarr',
                  dataset=wildcards.dataset, batch=range(batches))


if 'annotation_gff3' not in majiq_params:
    rule majiq_gff3_from_gtf:
        """Convert the reference GTF to GFF3 for MAJIQ."""
        input:
            ref_anno,
        output:
            majiq_annotation_gff3,
        params:
            outdir = str(ref_dir / 'majiq'),
        resources:
            mem_mb = 32000,
        shell:
            """
            mkdir -p {params.outdir}
            python3 {pantry_scripts:q}/gtf_to_majiq_gff3.py \
                --input {input} \
                --output {output}
            """


rule make_majiq_experiments_tsv:
    """Write MAJIQ experiment groups and BAM paths."""
    localrule: True
    input:
        bams = lambda w: sample_inputs(interm_dir / 'bam' / '{sample_id}.bam', w.dataset),
        bai = lambda w: sample_inputs(interm_dir / 'bam' / '{sample_id}.bam.bai', w.dataset),
    output:
        majiq_dir / 'experiments.tsv',
    params:
        group = majiq_params.get('group', 'pantry'),
    run:
        Path(output[0]).parent.mkdir(parents=True, exist_ok=True)
        with open(output[0], 'w') as out:
            out.write('group\tpath\n')
            for bam in input.bams:
                out.write(f'{params.group}\t{bam}\n')


rule majiq_build:
    """Build MAJIQ splice graph and per-sample junction coverage."""
    input:
        gff3 = majiq_annotation_gff3,
        experiments = rules.make_majiq_experiments_tsv.output,
    output:
        build = directory(majiq_build_dir),
    params:
        outdir = str(majiq_build_dir),
        min_experiments = majiq_min_experiments,
        license = majiq_license,
    conda: 'majiq3'
    threads: majiq_threads
    resources:
        mem_mb = 64000,
        runtime = '12h',
    shell:
        """
        mkdir -p {params.outdir}

        majiq build \
            --license {params.license} \
            --all-introns \
            --min-experiments {params.min_experiments} \
            --nthreads {threads} \
            --overwrite \
            {input.gff3} \
            {input.experiments} \
            {params.outdir}
        """


rule majiq_psi_coverage:
    """Calculate MAJIQ PSI coverage in sample batches."""
    input:
        build = rules.majiq_build.output.build,
    output:
        psicov = directory(majiq_psicov_dir / 'batch_{batch}.psicov.zarr'),
    params:
        prefixes = majiq_batch_prefixes,
        sj = majiq_batch_sj,
        license = majiq_license,
    conda: 'majiq3'
    threads: majiq_threads
    resources:
        mem_mb = 32000,
    shell:
        """
        rm -rf {output.psicov}
        majiq psi-coverage \
            --license {params.license} \
            --nthreads {threads} \
            --prefixes {params.prefixes} \
            --overwrite \
            {input.build}/splicegraph.zarr \
            {output.psicov} \
            {params.sj}
        """


rule majiq_psi:
    """Estimate MAJIQ PSI values across all batches."""
    input:
        build = rules.majiq_build.output.build,
        psicov = majiq_psicov_inputs,
    output:
        majiq_dir / 'majiq.psi.tsv',
    params:
        license = majiq_license,
    conda: 'majiq3'
    threads: majiq_threads
    resources:
        mem_mb = 64000,
    shell:
        """
        majiq psi \
            --license {params.license} \
            --splicegraph {input.build}/splicegraph.zarr \
            --output-tsv {output} \
            --quantiles 0.025 0.5 0.975 \
            --nthreads {threads} \
            --overwrite \
            {input.psicov}
        """


rule extract_retained_introns:
    """Extract retained-intron rows from MAJIQ PSI output."""
    input:
        majiq_dir / 'majiq.psi.tsv',
    output:
        majiq_dir / 'retained_intron_psi.tsv.gz',
    resources:
        mem_mb = 32000,
    shell:
        """
        python3 {pantry_scripts:q}/intron_retention/extract_ir_psi.py \
            --input {input} \
            --output {output}
        """


rule assemble_intron_retention_bed:
    """Convert MAJIQ retained-intron PSI values into BED format."""
    input:
        ir = rules.extract_retained_introns.output,
        ref_anno = ref_anno,
    output:
        bed = output_dir / 'unnorm' / 'intron_retention.bed',
    params:
        unnorm_dir = str(output_dir / 'unnorm'),
    resources:
        mem_mb = 32000,
    shell:
        """
        mkdir -p {params.unnorm_dir}
        python3 {pantry_scripts:q}/assemble_bed.py intron-retention \
            --input {input.ir} \
            --ref-anno {input.ref_anno} \
            --output {output.bed}
        """


rule normalize_intron_retention:
    """Quantile-normalize retained-intron PSI values for QTL mapping."""
    input:
        bed = output_dir / 'unnorm' / 'intron_retention.bed',
        samples = dataset_samples_file,
    output:
        output_dir / 'intron_retention.bed.gz',
    params:
        bed = str(output_dir / 'intron_retention.bed'),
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


rule pheno_groups_intron_retention:
    """Group retained-intron phenotypes by gene for tensorQTL."""
    localrule: True
    input:
        output_dir / 'intron_retention.bed.gz',
    output:
        output_dir / 'intron_retention.phenotype_groups.txt',
    shell:
        """
        zcat < {input} \
            | tail -n +2 \
            | cut -f4 \
            | awk '{{ g=$1; sub(/__.*$/, "", g); print $1 "\t" g }}' \
            > {output}
        """
