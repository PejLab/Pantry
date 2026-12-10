#!/usr/bin/env bash
# Run from the analysis directory. Pass additional Snakemake arguments as needed.
set -euo pipefail
if [[ ${1:-} != phenotyping && ${1:-} != pheast ]]; then
    echo "Usage: bash $0 {phenotyping|pheast} [snakemake options]" >&2
    exit 2
fi
stage=$1
shift
repo_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
snakemake -s "$repo_dir/workflow/$stage.smk" --configfile project.yml "$@" --rulegraph |
    dot -Tpng > "${stage}_diagram.png"
