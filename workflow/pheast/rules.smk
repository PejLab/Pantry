import gzip
from pathlib import Path
import pandas as pd
from scripts.twas_batches import batch_ranges as twas_batch_ranges

pantry_scripts = Path(workflow.current_basedir) / 'scripts'

# This code validates and processes the configuration and sets global variables:
include: 'steps/setup.smk'

include: 'steps/covariates.smk'
for analysis in analyses:
    include: f'steps/{analysis}.smk'
