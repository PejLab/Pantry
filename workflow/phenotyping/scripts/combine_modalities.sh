# Combine Pantry BEDs for cross-modality cis-QTL mapping.
set -euo pipefail

output_dir=output
if [ "${1:-}" = "--output-dir" ]; then
    output_dir=${2:?Missing directory for --output-dir}
    shift 2
fi

if [ "$#" -lt 1 ]; then
    echo "Usage: bash combine_modalities.sh [--output-dir DIR] MODALITY [MODALITY ...]" >&2
    exit 1
fi

script_dir=$(dirname -- "${BASH_SOURCE[0]}")
phenotype_ids="$script_dir/../../common/phenotype_ids.py"
tmp_dir=$(mktemp -d -- "$output_dir/.cross_modality.XXXXXXXX")
trap 'rm -rf -- "$tmp_dir"' EXIT

first=1
for modality in "$@"; do
    zcat -- "$output_dir/$modality.bed.gz" | {
        IFS= read -r header
        if [ "$first" -eq 1 ]; then
            printf '%s\n' "$header" > "$tmp_dir/header"
        elif [ "$header" != "$(cat "$tmp_dir/header")" ]; then
            echo "BED header for $modality differs from the header for $1" >&2
            exit 1
        fi
        printf '%s\n' "$header"
        cat
    } | python3 "$phenotype_ids" validate --modality "$modality" |
        sed '1d' >> "$tmp_dir/rows.bed"
    first=0
done

{
    cat "$tmp_dir/header"
    LC_ALL=C sort -T "$tmp_dir" -k1,1 -k2,2n "$tmp_dir/rows.bed"
} > "$tmp_dir/cross_modality.bed"
python3 "$phenotype_ids" groups --modality cross_modality < "$tmp_dir/cross_modality.bed" \
    > "$tmp_dir/cross_modality.phenotype_groups.txt"
bgzip "$tmp_dir/cross_modality.bed"
tabix -p bed "$tmp_dir/cross_modality.bed.gz"

mv -- "$tmp_dir/cross_modality.bed.gz" "$tmp_dir/cross_modality.bed.gz.tbi" \
    "$tmp_dir/cross_modality.phenotype_groups.txt" "$output_dir/"
