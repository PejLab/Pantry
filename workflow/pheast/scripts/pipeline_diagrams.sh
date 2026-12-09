#!/usr/bin/env bash
# Run from the analysis directory after the phenotype BEDs are available.
set -euo pipefail
workflow_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
snakemake -s "$workflow_dir/pheast.smk" --configfile project.yml "$@" --rulegraph |
    dot -Tpng > diagram_steps.png
