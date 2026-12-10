import argparse
import gzip
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'workflow'))
from common.phenotype_ids import phenotype_gene

parser = argparse.ArgumentParser(description="Subset grouped phenotypes to N groups")
parser.add_argument("--in-bed", type=Path, required=True, help="Input phenotype BED file")
parser.add_argument("--out-bed", type=Path, required=True, help="Output phenotype BED file")
parser.add_argument("--out-groups", type=Path, required=True, help="Output phenotype groups file")
parser.add_argument("--modality", required=True, help="Modality prefix for phenotype IDs")
parser.add_argument("--chrom", type=str, help="Subset to phenotypes on this chromosome")
parser.add_argument("--n-groups", type=int, help="Number of groups to keep")
args = parser.parse_args()

open_bed = gzip.open if args.in_bed.suffix == '.gz' else open
seen = set()
selected_genes = set()
with open_bed(args.in_bed, 'rt') as source, args.out_bed.open('w') as bed, args.out_groups.open('w') as groups:
    bed.write(next(source))
    for line in source:
        chrom, start, end, phenotype_id, samples = line.split('\t', 4)
        if args.chrom is not None and chrom != args.chrom:
            continue
        gene = phenotype_gene(phenotype_id, args.in_bed, args.modality)
        if phenotype_id in seen:
            raise ValueError(f'Duplicate Pantry phenotype ID {phenotype_id!r} in {args.in_bed}')
        seen.add(phenotype_id)
        if args.n_groups is not None and gene not in selected_genes and len(selected_genes) == args.n_groups:
            continue
        selected_genes.add(gene)
        bed.write(line)
        groups.write(f'{phenotype_id}\t{gene}\n')
