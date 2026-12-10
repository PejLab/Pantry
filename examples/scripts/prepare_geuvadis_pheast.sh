#!/usr/bin/env bash
# Run in an empty build directory with prepared phenotypes and genotypes
# for all 445 Geuvadis samples.
set -euo pipefail
if [[ $# != 4 ]]; then
    echo "Usage: bash $0 PHENOTYPE_DIR SAMPLES_FILE PLINK_PREFIX LD_SNP_LIST" >&2
    exit 2
fi
scripts_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
phenotype_ids="$scripts_dir/../../workflow/common/phenotype_ids.py"

phenodir=$1
genonew="input/GEUVADIS.445_samples.GRCh38.chr1_120Mb"

mkdir -p input/phenotypes
cp "$2" input/samples.txt

## Modalities with non-grouped phenotypes (one per gene)
for modality in expression stability; do
    tabix -h "$phenodir/$modality.bed.gz" chr1 |
        python3 "$phenotype_ids" validate --modality "$modality" |
        awk 'NR <= 201' | bgzip -c > "input/phenotypes/$modality.bed.gz"
    tabix -p bed "input/phenotypes/${modality}.bed.gz"
done

## Modalities with grouped phenotypes
for modality in alt_polyA alt_TSS isoforms intron_retention RNA_editing splicing; do
    python3 "$scripts_dir/subset_grouped_phenotypes.py" \
        --in-bed "$phenodir/$modality.bed.gz" \
        --modality "$modality" \
        --out-bed "input/phenotypes/${modality}.bed" \
        --out-groups "input/phenotypes/${modality}.phenotype_groups.txt" \
        --chrom chr1 \
        --n-groups 200

    bgzip -f "input/phenotypes/${modality}.bed"
    tabix -p bed "input/phenotypes/${modality}.bed.gz"
done

plink2 --bfile "$3" --chr 1 --make-bed --from-bp 1 --to-bp 120000000 --output-chr chrM --out "$genonew"

grep '^chr1_' "$4" > input/ld_snps_chr1.txt

tar -czf example_input_pheast.tar.gz input/phenotypes input/samples.txt input/ld_snps_chr1.txt \
    "$genonew.bed" "$genonew.bim" "$genonew.fam"
