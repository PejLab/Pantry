from collections import defaultdict
from collections.abc import Mapping
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
import re

# Each module runs the ordinary stage rules with its own dataset configuration.
stage_snakefile = Path(workflow.current_basedir).parent / stage / 'Snakefile'
pantry_scripts = stage_snakefile.parent / 'scripts'
datasets = config['datasets']
if not datasets:
    raise ValueError('Specify at least one dataset')

def validate_name(name):
    if not isinstance(name, str) or not re.fullmatch(r'[A-Za-z0-9_-]+', name):
        raise ValueError(f'Invalid project dataset or group name: {name!r}')

group_for = {}
groups = config.get('splicing_groups', {}) if stage == 'phenotyping' else {}
for group, members in groups.items():
    validate_name(group)
    if not isinstance(members, list) or not members:
        raise ValueError(f'Splicing group {group} requires a list of datasets')
    for member in members:
        if member not in datasets or member in group_for:
            raise ValueError(f'Unknown or repeated splicing group member: {member}')
        group_for[member] = group

targets = []
dataset_junctions = {}
group_refs = {}
shared_refs = {}
reference_producers = defaultdict(list)
directory_owners = {}
group_dir = Path('phenotyping/splicing_groups')

# A Slurm profile can target e.g. tensorqtl_cis by its single-dataset
# rule name. Carry those settings into each module, keeping explicit overrides.
def dataset_overrides(overrides):
    expanded = {}
    for dataset in datasets:
        for rule, value in overrides.items():
            alias = f'data_{dataset}_{rule}'
            if alias in overrides and isinstance(value, Mapping):
                expanded[alias] = value.copy()
                expanded[alias].update(overrides[alias])
            else:
                expanded[alias] = overrides.get(alias, value)
    return {**overrides, **expanded}

resources = workflow.resource_settings
workflow.resource_settings = replace(
    resources,
    overwrite_resources=dataset_overrides(resources.overwrite_resources),
    overwrite_threads=dataset_overrides(resources.overwrite_threads),
)

for dataset, settings in datasets.items():
    validate_name(dataset)
    # Top-level stage settings are defaults. A dataset can replace each option.
    options = deepcopy(config[stage])
    if 'samples_file' in settings:
        options['samples_file'] = settings['samples_file']
    options.update(deepcopy(settings.get(stage, {})))
    if not options.get('samples_file'):
        raise ValueError(f'Missing samples_file for {dataset}')
    dataset_dir = Path(stage) / dataset
    options.setdefault('intermediate_dir', str(dataset_dir / 'intermediate'))
    options.setdefault('output_dir', str(dataset_dir / 'output'))
    private_dirs = [options['intermediate_dir'], options['output_dir']]
    if stage == 'pheast':
        options['project_dataset'] = dataset
        phenotyping = config.get('phenotyping', {}) | settings.get('phenotyping', {})
        options.setdefault('phenotype_dir', phenotyping.get('output_dir', str(Path('phenotyping') / dataset / 'output')))
    else:
        options.setdefault('intermediate_ref_dir', 'phenotyping/reference')
        ref_dir = Path(options['intermediate_ref_dir']).expanduser()
        refs = tuple(Path(options[k]).expanduser().resolve() for k in ('ref_genome', 'ref_anno'))
        ref_dir, previous_refs = shared_refs.setdefault(ref_dir.resolve(), (ref_dir, refs))
        options['intermediate_ref_dir'] = str(ref_dir)
        if previous_refs != refs:
            raise ValueError(f'Incompatible reference FASTA/GTF for {ref_dir}')
        if dataset in group_for:
            group = group_for[dataset]
            if 'splicing' not in options['modality_groups']:
                raise ValueError(f'Splicing is disabled for grouped dataset {dataset}')
            if group_refs.setdefault(group, refs) != refs:
                raise ValueError(f'Incompatible reference FASTA/GTF in splicing group {group}')
            options['splicing_cluster'] = str(group_dir / group / 'leafcutter_refined')
            options['splicing_cluster_genes'] = str(group_dir / group / 'cluster_genes.tsv')
        if options.get('laddr', {}).get('enabled'):
            laddr = options['laddr']
            laddr.setdefault('project_dir', str(Path(options['intermediate_dir']) / 'laddr'))
            laddr.setdefault('dataset_name', dataset)
            private_dirs.append(laddr['project_dir'])

    for directory in private_dirs:
        owner = directory_owners.setdefault(Path(directory).expanduser().resolve(), dataset)
        if owner != dataset:
            raise ValueError(f'{owner} and {dataset} share a dataset-specific directory: {directory}')

    module_name = f'data_{dataset}'
    rule_prefix = module_name + '_'
    previous_rules = set(workflow.rules)
    module:
        name: module_name
        snakefile: stage_snakefile
        config: options
    use rule * from module_name as rule_prefix*

    targets.extend(getattr(rules, rule_prefix + 'all').input)
    if dataset in group_for:
        junctions = getattr(rules, rule_prefix + 'cluster_junctions').input.junctions
        if len(set(junctions)) != len(junctions):
            raise ValueError(f'Duplicate samples in dataset {dataset}')
        dataset_junctions[dataset] = junctions
    if stage == 'phenotyping':
        # Identical reference outputs have equivalent producers. Select one,
        # including for the two generic indexing rules used by every module.
        for imported in set(workflow.rules) - previous_rules:
            if imported.output:
                first = Path(imported.output[0])
                if first.is_relative_to(ref_dir) or str(first).startswith('{basename}.'):
                    reference_producers[tuple(imported.output)].append(imported.name)

for producers in reference_producers.values():
    if len(producers) > 1:
        workflow.ruleorder(*producers)

if groups:
    include: 'shared_splicing.smk'
