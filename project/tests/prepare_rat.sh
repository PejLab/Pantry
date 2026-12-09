#!/usr/bin/env bash
# Run in an empty project directory. Both mock datasets use the same rat RNA-seq
# fixture, split with one overlapping animal to exercise repeated sample IDs.
set -euo pipefail
repo_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
data_root=${1:-"$repo_dir/test_data"}
rna=$(realpath "$data_root/test_data_rat")
geno=$(realpath "$data_root/test_data_rat_pheast")/geno.chr1
mkdir -p inputs
sed -n '1,9p' "$rna/samples.txt" > inputs/first.txt
sed -n '9,$p' "$rna/samples.txt" > inputs/second.txt
for dataset in first second; do
    aligned="phenotyping/$dataset/intermediate/star_out"
    mkdir -p "$aligned"
    while read -r sample; do
        ln -s "$rna/bam/$sample.Aligned.sortedByCoord.out.bam" "$aligned/"
    done < "inputs/$dataset.txt"
done
cat > project.yml <<YAML
datasets:
  first:
    samples_file: inputs/first.txt
  second:
    samples_file: inputs/second.txt
splicing_groups:
  rat: [first, second]
phenotyping:
  fastq_dir: $rna/fastq
  fastq_map: $rna/fastq_map.txt
  read_length: 75
  ref_genome: $rna/Rattus_norvegicus.Rnor_6.0.dna.toplevel.chr1_0-8Mb.fa
  ref_anno: $rna/Rattus_norvegicus.Rnor_6.0.99.chr1_0-8Mb.gtf
  modality_groups:
    splicing:
      files: [splicing.bed.gz, splicing.bed.gz.tbi, splicing.phenotype_groups.txt]
pheast:
  geno_prefix: $geno
  modalities:
    splicing: {grouped: true}
  analyses:
    qtl:
      files: ['{modality}.cis_qtl.txt.gz']
YAML
