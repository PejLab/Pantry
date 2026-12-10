rule prune_for_covar:
    """Prune genotypes to compute covariate PCs.
    --indep-pairwise parameters are based on GTEx methods.
    """
    input:
        multiext(geno_prefix, '.bed', '.bim', '.fam'),
    output:
        multiext(str(interm_dir / 'covar' / 'geno_pruned'), '.bed', '.bim', '.fam'),
    params:
        geno_prefix = geno_prefix,
        pruned_dir = str(interm_dir / 'covar'),
        pruned_prefix = str(interm_dir / 'covar' / 'geno_pruned'),
    shell:
        # --geno 0.05 filters variants with >5% missing values (the rest will be imputed).
        # Default is 0 so that samples with many more genotyped variants than others don't
        # result in other samples having mostly missing values after pruning.
        """
        mkdir -p {params.pruned_dir}
        plink2 \
            --bfile {params.geno_prefix} \
            --geno 0.00 \
            --maf 0.05 \
            --indep-pairwise 200 100 0.1 \
            --out {params.pruned_prefix}
        plink2 \
            --bfile {params.geno_prefix} \
            --extract {params.pruned_prefix}.prune.in \
            --make-bed \
            --out {params.pruned_prefix}
        """

rule covariates:
    """Compute genotype and expression PCs and combine."""
    input:
        geno = multiext(str(interm_dir / 'covar' / 'geno_pruned'), '.bed', '.bim', '.fam'),
        bed = phenotype_bed,
    output:
        interm_dir / 'covar' / '{modality}.covar.tsv',
    params:
        pruned_prefix = str(interm_dir / 'covar' / 'geno_pruned'),
        n_geno_pcs = 5,
        n_pheno_pcs = 20,
    resources:
        mem_mb = 32000,
    shell:
        """
        Rscript {pantry_scripts:q}/covariates.R \
            {params.pruned_prefix} \
            {input.bed} \
            {params.n_geno_pcs} \
            {params.n_pheno_pcs} \
            {output}
        """

rule plink_covariates:
    """Convert covariates to PLINK format."""
    localrule: True
    input:
        covar = interm_dir / 'covar' / '{modality}.covar.tsv',
        fam = f'{geno_prefix}.fam',
        samples = cohort_file,
        matching = pantry_scripts / 'input_matching.py',
    output:
        plink = interm_dir / 'covar' / '{modality}.covar.plink.tsv',
    run:
        with open(input.covar) as handle:
            samples = handle.readline().rstrip('\r\n').split('\t')[1:]
        require_same_samples(read_sample_list(input.samples), samples, input.covar)
        sample_ids = resolve_sample_ids(read_families(input.fam), samples, input.covar)
        covar = pd.read_csv(input.covar, sep='\t', index_col=0, dtype=str).T
        covar.insert(0, 'IID', samples)
        covar.insert(0, 'FID', [fid for fid, iid in sample_ids])
        covar.to_csv(output.plink, sep='\t', index=False, header=False)
