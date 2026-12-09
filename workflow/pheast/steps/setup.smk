"""This script is loaded near the beginning of the main Pheast Snakefile.

It validates and processes the configuration and sets global variables.
"""

def validate_config(config: dict):
    """Validate the configuration"""
    if len(config.keys()) == 0:
        raise Exception('No config file provided.')
    fields = [
        'geno_prefix',
        'modalities',
        'analyses',
    ]
    for field in fields:
        if field not in config.keys():
            raise Exception(f'{field} not in config file.')

    # 'cross_modality' pseudomodality should only be used for cross-modality cis-QTL mapping
    if 'cross_modality' in config['modalities']:
        if any([x != 'qtl' for x in config['analyses']]) or '{modality}.trans_qtl.txt.gz' in config['analyses']['qtl']['files']:
            raise ValueError('The "cross_modality" modality should only be used with analysis "qtl" for cross-modality cis-QTL mapping.')

def process_config(config: dict):
    """Prepare user config for use in the pipeline.
    
    Updates some values in place to expand paths and parse numbers.
    """
    paths = [
        'geno_prefix',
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
geno_prefix = pheast_config['geno_prefix']
modalities = pheast_config['modalities']
analyses = pheast_config['analyses']
geno_samples = set(pd.read_csv(geno_prefix + '.fam', sep=r'\s+', header=None, dtype=str)[1])
pheast_samples = {}
phenotype_dirs = {}
phenotype_chroms = {}
for dataset, settings in datasets.items():
    overrides = settings.get('pheast', {})
    unsupported = overrides.keys() - {'samples_file', 'phenotype_dir'}
    if unsupported:
        raise ValueError(f'Unsupported Pheast overrides for {dataset}: {sorted(unsupported)}')
    samples_path = overrides.get('samples_file', settings.get('samples_file', pheast_config.get('samples_file')))
    samples = pd.read_csv(Path(samples_path).expanduser(), sep='\t', header=None, dtype=str)[0].tolist()
    missing = set(samples) - geno_samples
    if missing:
        raise ValueError(f'Samples missing from genotypes for {dataset}: {sorted(missing)}')
    pheast_samples[dataset] = samples
    default_dir = pheast_config.get('phenotype_dir', f'phenotyping/{dataset}/output')
    phenotype_dirs[dataset] = Path(overrides.get('phenotype_dir', default_dir)).expanduser()
    for modality in modalities:
        bed = phenotype_dirs[dataset] / f'{modality}.bed.gz'
        with gzip.open(bed, 'rt') as handle:
            bed_samples = handle.readline().rstrip('\r\n').split('\t')[4:]
        if sorted(bed_samples) != sorted(samples) or len(set(samples)) != len(samples):
            raise ValueError(f'Sample columns in {bed} must match the unique sample IDs for {dataset}')
        chroms = pd.read_csv(bed, sep='\t', usecols=[0], dtype=str)
        phenotype_chroms[dataset, modality] = chroms.iloc[:, 0].unique().tolist()

def phenotype_bed(wildcards):
    return phenotype_dirs[wildcards.dataset] / f'{wildcards.modality}.bed.gz'

outputs = []
for analysis, params in analyses.items():
    if analysis == 'qtl':
        outputs.extend(expand(output_dir / analysis / 'genotype_qc.tsv', dataset=datasets))
    for filename in params['files']:
        outputs.extend(expand(output_dir / analysis / filename, dataset=datasets, modality=modalities))

qtl_min_allele_count = pheast_config['qtl_min_allele_count']
qtl_maf_threshold = pheast_config.get('qtl_maf_threshold')
