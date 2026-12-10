rule calculate_heritability_chr_batch:
    """Get heritability for phenotypes in one batch using plink and gcta64.
    
    Runs one batch of phenotypes from one chromosome. Batches are
    assigned using the last digit of the TSS position (i.e. the `end` column)
    so that phenotypes for the same gene are in the same batch.
    """
    input:
        bed = phenotype_bed,
        geno = multiext(geno_prefix, '.bed', '.bim', '.fam'),
        covar = interm_dir / 'covar' / '{modality}.covar.plink.tsv',
        samples = cohort_file,
        script = pantry_scripts / 'heritability.py',
        matching = pantry_scripts / 'input_matching.py',
        phenotype_ids = phenotype_id_script,
    output:
        hsq = interm_dir / 'heritability' / '{modality}.hsq.{chrom}.batch{batch}.tsv',
    params:
        geno_prefix = geno_prefix,
    resources:
        mem_mb = 8000,
        runtime = '24h',
    shell:
        """
        work=$(mktemp -d "$(dirname {output.hsq:q})/.hsq.XXXXXXXX")
        trap 'rm -rf -- "$work"' EXIT
        python3 {input.script:q} \
            --bed {input.bed:q} \
            --geno {params.geno_prefix:q} \
            --covar {input.covar:q} \
            --samples {input.samples:q} \
            --chrom {wildcards.chrom:q} \
            --batch {wildcards.batch} \
            --grm-dir "$work" \
            --tmp-dir "$work" \
            --output {output.hsq:q}
        """

rule combine_heritability_chr:
    """Combine per-chromosome heritability stats into one file"""
    input:
        lambda w: expand(interm_dir / 'heritability' / '{modality}.hsq.{chrom}.batch{batch}.tsv', modality=w.modality, dataset=w.dataset, chrom=phenotype_chroms[w.dataset, w.modality], batch=range(10)),
    output:
        hsq = output_dir / 'heritability' / '{modality}.hsq.tsv',
    params:
        hsq_dir = str(output_dir / 'heritability'),
    shell:
        """
        mkdir -p {params.hsq_dir}
        head -n 1 {input[0]} > {output.hsq}
        for FILE in {input}; do
            tail -n +2 $FILE >> {output.hsq}
        done
        """
