#!/usr/bin/env bash
# Run in an empty build directory with the full Geuvadis reads, alignments
# and references. Use the 16 samples selected for the published archive.
set -euo pipefail
if [[ $# != 6 ]]; then
    echo "Usage: bash $0 FASTQ_DIR FASTQ_MAP BAM_DIR GENOME_FASTA ANNOTATION_GTF EDIT_SITES_BED" >&2
    exit 2
fi
scripts_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

mkdir -p input/ref
cat > input/samples.txt <<'SAMPLES'
HG00108
HG00120
HG00185
HG00231
HG00240
HG00275
HG00328
HG00339
NA07357
NA11843
NA12872
NA19129
NA19175
NA20516
NA20518
NA20521
SAMPLES
python3 "$scripts_dir/subset_fastq.py" "$1" "$2" "$3"

gtfnew="input/ref/Homo_sapiens.GRCh38.106.chr1_0-2Mb.gtf"
awk '/^#/ || ($1 == "1" && $4 < 2000000 && $5 < 2000000)' "$5" > "$gtfnew"
fanew="input/ref/Homo_sapiens.GRCh38.dna.primary_assembly.chr1_0-2Mb.fa"
# Read through the first 2 Mb of chromosome 1 in the source FASTA.
samtools faidx "$4" 1:1-2000000 | sed '1s/.*/>1/' > "$fanew"
samtools faidx "$fanew"
edit_sites="input/ref/All.AG.stranded.annovar.Hg38_multianno.AnnoAlu.AnnoRep.NR.chr1_0-2Mb.nochr.bed"
awk 'BEGIN {FS = OFS = "\t"} ($1 == "1" || $1 == "chr1") && $3 <= 2000000 { $1 = "1"; print }' "$6" > "$edit_sites"

tar -czf example_input_phenotyping.tar.gz input
