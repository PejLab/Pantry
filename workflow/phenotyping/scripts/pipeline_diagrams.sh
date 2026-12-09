#!/usr/bin/env bash
# Run from the analysis directory. Pass additional Snakemake arguments as needed.
set -euo pipefail
workflow_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
snakemake -s "$workflow_dir/phenotyping.smk" --configfile project.yml "$@" --rulegraph |
    dot -Tpng > diagram_steps.png
