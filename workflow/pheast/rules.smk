import gzip
from pathlib import Path
import pandas as pd
from common.phenotype_ids import phenotype_groups
from scripts.input_matching import (
    read_families, read_sample_list, require_chromosomes, require_same_samples, resolve_sample_ids,
)
from scripts.twas_batches import batch_ranges as twas_batch_ranges

pantry_scripts = Path(workflow.current_basedir) / 'scripts'
phenotype_id_script = pantry_scripts.parent.parent / 'common' / 'phenotype_ids.py'

# This code validates and processes the configuration and sets global variables:
include: 'steps/setup.smk'

include: 'steps/covariates.smk'
for analysis in analyses:
    include: f'steps/{analysis}.smk'
