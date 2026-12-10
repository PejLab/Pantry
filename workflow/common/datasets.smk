import re

project = config
if 'datasets' not in project:
    raise ValueError('Missing top-level datasets section. Pass your Pantry manifest with --configfile.')
datasets = project['datasets']
if not datasets or any(not re.fullmatch(r'[A-Za-z0-9_-]+', name) for name in datasets):
    raise ValueError('Specify at least one dataset with an alphanumeric, underscore or hyphen name')

wildcard_constraints:
    dataset = '|'.join(map(re.escape, datasets))
