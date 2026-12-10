"""This script is loaded near the beginning of the main phenotyping Snakefile.

It validates and processes the configuration and sets global variables.
"""

from copy import deepcopy


def load_fastq_map(map_file: Path, fastq_dir: Path, paired_end=None) -> dict:
    """Load the FASTQ file paths for each sample.
    
    Returns a dictionary where each value is a tuple (paths, is_paired).
    paths is either a list (single-end) or tuple of two lists (paired-end).
    is_paired is a boolean indicating if the sample is paired-end.
    """
    paths = {}
    with open(map_file, 'r') as f:
        for line in f.read().splitlines():
            fields = line.split('\t')
            sample_id = fields[-1]
            is_paired = len(fields) == 3
            
            if sample_id not in paths:
                paths[sample_id] = (([], []), is_paired) if is_paired else ([], is_paired)
            elif paths[sample_id][1] != is_paired:
                raise ValueError(f"Sample {sample_id} has mixed paired-end and single-end reads")
            
            if is_paired:
                paths[sample_id][0][0].append(str(fastq_dir / fields[0]))
                paths[sample_id][0][1].append(str(fastq_dir / fields[1]))
            else:
                paths[sample_id][0].append(str(fastq_dir / fields[0]))
    
    # Validate against config if specified
    if paired_end is not None:
        for sample_id, (_, is_paired) in paths.items():
            if is_paired != paired_end:
                raise ValueError(f"Sample {sample_id} has {'paired' if is_paired else 'single'}-end reads, but config specifies {'paired' if paired_end else 'single'}-end")
    
    return paths

def validate_config(config: dict):
    """Check that the config has all required fields with valid values"""
    if len(config.keys()) == 0:
        raise Exception('No config file provided, or it is empty.')
    required = [
        'fastq_dir',
        'fastq_map',
        'read_length',
        'ref_genome',
        'ref_anno',
        'samples_file',
        'modality_groups',
    ]
    for field in required:
        if field not in config:
            raise KeyError(f'Required config field missing: {field}')

    if not config['ref_anno'].lower().endswith('.gtf'):
        raise ValueError('ref_anno must be an uncompressed GTF file')
    
    # paired_end is now optional
    if 'paired_end' in config:
        if not isinstance(config['paired_end'], bool):
            raise ValueError('paired_end must be True or False')
    
    if type(config['read_length']) is not int or config['read_length'] < 1:
        raise ValueError('read_length must be a positive integer')

    if not isinstance(config.get('cross_modality', False), bool):
        raise ValueError('cross_modality must be True or False')
    
    # fragment length parameters only required for single-end samples
    if 'paired_end' in config and not config['paired_end']:
        if 'fragment_length_mean' not in config:
            raise KeyError('fragment_length_mean required for single-end data')
        if 'fragment_length_sd' not in config:
            raise KeyError('fragment_length_sd required for single-end data')

    if 'laddr' in config:
        if not isinstance(config['laddr'], dict):
            raise ValueError('laddr must be a mapping')
        if 'enabled' in config['laddr'] and not isinstance(config['laddr']['enabled'], bool):
            raise ValueError('laddr.enabled must be True or False')
        if 'use_existing_bins' in config['laddr'] and not isinstance(config['laddr']['use_existing_bins'], bool):
            raise ValueError('laddr.use_existing_bins must be True or False')
        if 'regress_modalities' in config['laddr']:
            if not isinstance(config['laddr']['regress_modalities'], list) or any(not isinstance(x, str) for x in config['laddr']['regress_modalities']):
                raise ValueError('laddr.regress_modalities must be a list of strings')

def available_modalities(modality_groups: dict) -> list:
    """Get phenotype modality names with normalized BED outputs."""
    modalities = []
    for params in modality_groups.values():
        for f in params['files']:
            if f.endswith('.bed.gz'):
                modalities.append(f.removesuffix('.bed.gz'))
    return sorted(set(modalities))

def process_config(config: dict):
    """Prepare user config for use in the pipeline.
    
    Updates some values in place to expand paths and parse numbers.
    """
    paths = [
        'fastq_dir',
        'fastq_map',
        'ref_genome',
        'ref_anno',
        'samples_file',
        'intermediate_ref_dir',
    ]
    for path in paths:
        if path in config.keys():
            config[path] = Path(config[path]).expanduser()

    samples = pd.read_csv(config['samples_file'], sep='\t', header=None, dtype=str)[0].tolist()
    config['samples'] = samples

    config['fastq_map'] = load_fastq_map(config['fastq_map'], config['fastq_dir'], config.get('paired_end', None))

    if 'laddr' in config:
        laddr = config['laddr']
        laddr.setdefault('enabled', False)
        laddr.setdefault('use_existing_bins', False)
        laddr.setdefault('min_samples_expressed', 0.5)
        laddr.setdefault('binning_method', 'adaptive_diffvar')
        laddr.setdefault('batch_size', 40)
        laddr.setdefault('max_bin_width', 1024)
        laddr.setdefault('adaptive_max_samples', 256)
        laddr.setdefault('adaptive_bins_per_gene', 256)
        laddr.setdefault('adaptive_min_mean_total_covg', 128)
        laddr.setdefault('adaptive_max_corr', 0.8)
        laddr.setdefault('model_var_explained_max', 0.8)
        laddr.setdefault('model_n_pcs_max', 16)
        laddr.setdefault('bam_coverage_threads', 4)
        laddr.setdefault('bam_coverage_bin_size', 1)
        if 'existing_info_dir' in laddr:
            laddr['existing_info_dir'] = Path(laddr['existing_info_dir']).expanduser()
        if 'existing_bins_dir' in laddr:
            laddr['existing_bins_dir'] = Path(laddr['existing_bins_dir']).expanduser()
        if 'regress_modalities' not in laddr:
            laddr['regress_modalities'] = available_modalities(config['modality_groups'])
        valid_modalities = set(available_modalities(config['modality_groups']))
        invalid = sorted(set(laddr['regress_modalities']) - valid_modalities)
        if invalid:
            raise ValueError(f'laddr.regress_modalities contains unknown modality names: {", ".join(invalid)}')
        if laddr['use_existing_bins']:
            if 'existing_info_dir' not in laddr or 'existing_bins_dir' not in laddr:
                raise KeyError('laddr.existing_info_dir and laddr.existing_bins_dir are required when laddr.use_existing_bins is true')

def validate_reference(ref_genome: Path, ref_anno: Path):
    """Validate the reference genome and annotations.
    
    Confirm both files exist and that the GTF includes transcript entries, which
    are lacking in some annotation files such as RefSeq Select GTFs.
    """
    if not ref_genome.exists():
        raise FileNotFoundError(f'Reference genome file not found: {ref_genome}')
    if not ref_anno.exists():
        raise FileNotFoundError(f'Reference annotation file not found: {ref_anno}')

    has_transcript = False
    with open(ref_anno, 'r') as fh:
        checked = 0
        for line in fh:
            if line.startswith('#'):
                continue
            cols = line.split('\t')
            if cols[2] == 'transcript':
                has_transcript = True
                break
            checked += 1
            if checked >= 1000:
                break
    if not has_transcript:
        raise ValueError(f'Reference annotation file does not contain transcript entries (at least not in the first 1000 lines): {ref_anno}')

pipeline_config = deepcopy(project['phenotyping'])
interm_dir = Path('phenotyping/{dataset}/intermediate')
output_dir = Path('phenotyping/{dataset}/output')
ref_dir = Path(pipeline_config.get('intermediate_ref_dir', 'phenotyping/reference')).expanduser()
phenotyping_data = {}
for dataset, settings in datasets.items():
    options = deepcopy(pipeline_config)
    overrides = settings.get('phenotyping', {})
    unsupported = overrides.keys() - {'samples_file', 'fastq_map', 'fastq_dir', 'read_length', 'paired_end'}
    if unsupported:
        raise ValueError(f'Unsupported phenotyping overrides for {dataset}: {sorted(unsupported)}')
    if 'samples_file' in settings:
        options['samples_file'] = settings['samples_file']
    options.update(overrides)
    validate_config(options)
    process_config(options)
    if len(set(options['samples'])) != len(options['samples']):
        raise ValueError(f'Duplicate samples in {dataset}')
    phenotyping_data[dataset] = options

def sample_inputs(pattern, dataset):
    return expand(str(pattern), dataset=dataset, sample_id=phenotyping_data[dataset]['samples'])

def dataset_samples_file(wildcards):
    return phenotyping_data[wildcards.dataset]['samples_file']

# These settings are shared across datasets.
pipeline_config = next(iter(phenotyping_data.values()))
ref_genome = pipeline_config['ref_genome']
ref_anno = pipeline_config['ref_anno']
ref_cdna = ref_dir / 'cDNA.fa.gz'
validate_reference(ref_genome, ref_anno)

modality_groups = pipeline_config['modality_groups']
laddr_config = pipeline_config.get('laddr', {})
laddr_enabled = laddr_config.get('enabled', False)

if 'RNA_editing' in modality_groups:
    rna_editing_params = modality_groups['RNA_editing']
    edit_sites_bed = rna_editing_params['edit_sites_bed']
    edit_sites_min_coverage = rna_editing_params['edit_sites_min_coverage']
    configured_min_samples = rna_editing_params['edit_sites_min_samples']
    edit_sites_min_samples_fraction = rna_editing_params.get('edit_sites_min_samples_fraction', 0.1)
    edit_sites_cluster = rna_editing_params.get('edit_sites_cluster', True)
    edit_sites_correlation_threshold = rna_editing_params.get('edit_sites_correlation_threshold', 0.9)
    edit_sites_bed = Path(edit_sites_bed).expanduser()
    if not edit_sites_bed.exists():
        raise FileNotFoundError(f'Edit sites BED file not found: {edit_sites_bed}')
def edit_sites_min_samples(wildcards):
    n = len(phenotyping_data[wildcards.dataset]['samples'])
    return min(n, max(configured_min_samples, math.ceil(edit_sites_min_samples_fraction * n)))

outputs = [
    output_dir / filename
    for params in modality_groups.values()
    for filename in params['files']
]
if laddr_enabled:
    outputs.extend(output_dir / name for name in (
        'latent_residual.bed.gz', 'latent_residual.bed.gz.tbi',
        'latent_residual.phenotype_groups.txt',
    ))

cross_modality_enabled = pipeline_config.get('cross_modality', False)
if cross_modality_enabled:
    cross_modality_sources = [
        modality for modality in available_modalities(modality_groups)
        if modality != 'cross_modality'
    ]
    if laddr_enabled and 'latent_residual' not in cross_modality_sources:
        cross_modality_sources.append('latent_residual')
    if not cross_modality_sources:
        raise ValueError('cross_modality requires at least one normalized phenotype BED')
    outputs.extend(output_dir / name for name in (
        'cross_modality.bed.gz', 'cross_modality.bed.gz.tbi',
        'cross_modality.phenotype_groups.txt',
    ))
outputs = expand(outputs, dataset=datasets)

groups = project.get('splicing_groups', {})
group_for = {}
for group, members in groups.items():
    if not re.fullmatch(r'[A-Za-z0-9_-]+', group) or not isinstance(members, list) or not members:
        raise ValueError(f'Invalid splicing group: {group}')
    if 'splicing' not in modality_groups:
        raise ValueError('Splicing must be enabled to use splicing groups')
    for dataset in members:
        if dataset not in datasets or dataset in group_for:
            raise ValueError(f'Unknown or repeated splicing group member: {dataset}')
        group_for[dataset] = group

group_dir = Path('phenotyping/splicing_groups')

def shared_splicing_input(wildcards, filename):
    group = group_for.get(wildcards.dataset)
    return group_dir / group / filename if group else []
