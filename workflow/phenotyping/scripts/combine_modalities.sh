# Combine Pantry BEDs for cross-modality cis-QTL mapping.
# Run from phenotyping/<dataset>/ with the names of the modalities to combine.
set -euo pipefail

if [ "$#" -lt 1 ]; then
    echo "Usage: bash combine_modalities.sh expression splicing [other modalities...]" >&2
    exit 1
fi

script_dir=$(dirname -- "${BASH_SOURCE[0]}")
tmp_dir=$(mktemp -d output/.cross_modality.XXXXXXXX)
trap 'rm -rf -- "$tmp_dir"' EXIT

first=1
for modality in "$@"; do
    zcat "output/$modality.bed.gz" | {
        IFS= read -r header
        if [ "$first" -eq 1 ]; then
            printf '%s\n' "$header" > "$tmp_dir/header"
        elif [ "$header" != "$(cat "$tmp_dir/header")" ]; then
            echo "BED header for $modality differs from the header for $1" >&2
            exit 1
        fi
        awk -F '\t' -v prefix="$modality~" '
            index($4, prefix) != 1 {
                print "Expected " prefix " phenotype ID, found: " $4 > "/dev/stderr"
                exit 1
            }
            { print }
        '
    } >> "$tmp_dir/rows.bed"
    first=0
done

{
    cat "$tmp_dir/header"
    LC_ALL=C sort -T "$tmp_dir" -k1,1 -k2,2n "$tmp_dir/rows.bed"
} > "$tmp_dir/cross_modality.bed"
awk -f "$script_dir/phenotype_ids.awk" "$tmp_dir/cross_modality.bed" \
    > "$tmp_dir/cross_modality.phenotype_groups.txt"
bgzip "$tmp_dir/cross_modality.bed"
tabix -p bed "$tmp_dir/cross_modality.bed.gz"

mv -- "$tmp_dir/cross_modality.bed.gz" "$tmp_dir/cross_modality.bed.gz.tbi" \
    "$tmp_dir/cross_modality.phenotype_groups.txt" output/
