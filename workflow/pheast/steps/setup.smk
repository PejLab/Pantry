"""This script is loaded near the beginning of the main Pheast Snakefile.

It validates and processes the configuration and sets global variables.
"""

def validate_config(config: dict):
    """Validate the configuration"""
    if len(config.keys()) == 0:
        raise Exception('No config file provided.')
    fields = [
        'modalities',
        'analyses',
    ]
    for field in fields:
        if field not in config.keys():
            raise Exception(f'{field} not in config file.')


def process_config(config: dict):
    """Prepare user config for use in the pipeline.
    
    Updates some values in place to expand paths and parse numbers.
    """
    paths = [
        'twas_snps',
    ]
    for path in paths:
        if path in config.keys():
            config[path] = str(Path(config[path]).expanduser())


    if 'qtl_min_allele_count' not in config:
        config['qtl_min_allele_count'] = 10
    config['qtl_min_allele_count'] = int(config['qtl_min_allele_count'])

    if 'qtl_maf_threshold' in config and config['qtl_maf_threshold'] is not None:
        config['qtl_maf_threshold'] = float(config['qtl_maf_threshold'])

    if 'twas_models_per_job' not in config:
        config['twas_models_per_job'] = 200
    config['twas_models_per_job'] = int(config['twas_models_per_job'])
    if config['twas_models_per_job'] < 1:
        raise ValueError('twas_models_per_job must be at least 1')

    if 'twas_threads' not in config:
        config['twas_threads'] = 4
    config['twas_threads'] = int(config['twas_threads'])
    if config['twas_threads'] < 1:
        raise ValueError('twas_threads must be at least 1')

pheast_config = project['pheast'].copy()
validate_config(pheast_config)
process_config(pheast_config)

interm_dir = Path('pheast/{dataset}/intermediate')
output_dir = Path('pheast/{dataset}/output')
modalities = pheast_config['modalities']
analyses = pheast_config['analyses']
geno_prefixes = {}
geno_metadata = {}
pheast_samples = {}
sample_paths = {}
phenotype_dirs = {}
phenotype_chroms = {}
phenotype_counts = {}
selected_chroms = {}
for dataset, settings in datasets.items():
    overrides = settings.get('pheast', {})
    unsupported = overrides.keys() - {'samples_file', 'phenotype_dir', 'chromosomes', 'geno_prefix'}
    if unsupported:
        raise ValueError(f'Unsupported Pheast overrides for {dataset}: {sorted(unsupported)}')
    prefix = overrides.get('geno_prefix', pheast_config.get('geno_prefix'))
    if not isinstance(prefix, str) or not prefix.strip():
        raise ValueError(f'Specify a PLINK geno_prefix in datasets.{dataset}.pheast or in pheast')
    prefix = str(Path(prefix).expanduser())
    geno_prefixes[dataset] = prefix
    if prefix not in geno_metadata:
        families = read_families(prefix + '.fam')
        chromosomes = set(pd.read_csv(
            prefix + '.bim', sep=r'\s+', header=None, usecols=[0], dtype=str, keep_default_na=False
        )[0])
        geno_metadata[prefix] = families, chromosomes
    geno_families, geno_chroms = geno_metadata[prefix]
    samples_path = Path(overrides.get(
        'samples_file', settings.get('samples_file', pheast_config.get('samples_file'))
    )).expanduser()
    samples = read_sample_list(samples_path)
    resolve_sample_ids(geno_families, samples, f'dataset {dataset} ({samples_path})')
    sample_paths[dataset] = samples_path
    pheast_samples[dataset] = samples
    selection = overrides.get('chromosomes', pheast_config.get('chromosomes'))
    if selection is not None:
        if not isinstance(selection, list) or not selection or any(
            not isinstance(chrom, str) or not chrom or any(char.isspace() for char in chrom) or ',' in chrom
            for chrom in selection
        ) or len(set(selection)) != len(selection):
            raise ValueError(f'Pheast chromosomes for {dataset} must be a nonempty list of unique strings')
        require_chromosomes(selection, geno_chroms, f'chromosome selection for {dataset}')
        selected_chroms[dataset] = selection
    default_dir = pheast_config.get('phenotype_dir', f'phenotyping/{dataset}/output')
    phenotype_dirs[dataset] = Path(overrides.get('phenotype_dir', default_dir)).expanduser()
    for modality in modalities:
        bed = phenotype_dirs[dataset] / f'{modality}.bed.gz'
        with gzip.open(bed, 'rt') as handle:
            bed_samples = handle.readline().rstrip('\r\n').split('\t')[4:]
        require_same_samples(samples, bed_samples, f'{bed} for dataset {dataset}')
        features = pd.read_csv(bed, sep='\t', usecols=[0, 3], dtype=str, keep_default_na=False)
        phenotype_groups(features.iloc[:, 1], bed, modality)
        chroms = features.iloc[:, 0]
        if selection is not None:
            chroms = chroms[chroms.isin(selection)]
        if chroms.empty:
            raise ValueError(f'No phenotypes on chromosomes to analyze in {bed} for dataset {dataset}')
        require_chromosomes(chroms, geno_chroms, f'{bed} for dataset {dataset}')
        phenotype_chroms[dataset, modality] = chroms.unique().tolist()
        phenotype_counts[dataset, modality] = len(chroms)

def genotype_prefix(wildcards):
    return geno_prefixes[wildcards.dataset]

def genotype_files(wildcards):
    return multiext(genotype_prefix(wildcards), '.bed', '.bim', '.fam')

def source_phenotype_bed(wildcards):
    return phenotype_dirs[wildcards.dataset] / f'{wildcards.modality}.bed.gz'

selected_bed = interm_dir / 'selected_phenotypes' / '{modality}.bed.gz'

def phenotype_bed(wildcards):
    if wildcards.dataset in selected_chroms:
        return Path(str(selected_bed).format(dataset=wildcards.dataset, modality=wildcards.modality))
    return source_phenotype_bed(wildcards)

def cohort_file(wildcards):
    return sample_paths[wildcards.dataset]

if selected_chroms:
    rule select_phenotype_chromosomes:
        input:
            bed = source_phenotype_bed,
        output:
            bed = selected_bed,
            index = str(selected_bed) + '.tbi',
        params:
            chroms = lambda w: ','.join(selected_chroms[w.dataset]),
        shell:
            """
            zcat {input.bed:q} |
                awk -F '\t' -v chromosomes={params.chroms:q} '
                    BEGIN {{ split(chromosomes, list, ","); for (i in list) keep[list[i]] = 1 }}
                    NR == 1 || ($1 in keep)
                ' | bgzip -c > {output.bed:q}
            tabix -p bed {output.bed:q}
            """

outputs = []
single_modalities = [modality for modality in modalities if modality != 'cross_modality']
cis_qtl_suffixes = ('.cis_qtl.txt.gz', '.cis_independent_qtl.txt.gz')
for analysis, params in analyses.items():
    if analysis == 'qtl':
        outputs.extend(expand(output_dir / analysis / 'genotype_qc.tsv', dataset=datasets))
    for filename in params['files']:
        is_cis_qtl = analysis == 'qtl' and filename.endswith(cis_qtl_suffixes)
        if not is_cis_qtl and filename.startswith('cross_modality.'):
            continue
        outputs.extend(expand(
            output_dir / analysis / filename,
            dataset=datasets,
            modality=modalities if is_cis_qtl else single_modalities,
        ))

qtl_min_allele_count = pheast_config['qtl_min_allele_count']
qtl_maf_threshold = pheast_config.get('qtl_maf_threshold')
