# Run in python script to use random_tiebreak option
# Based on examples at https://github.com/broadinstitute/tensorqtl

import argparse
import gzip
from pathlib import Path
import sys
import pandas as pd
from rpy2.robjects.packages import importr
import tensorqtl
from tensorqtl import genotypeio, cis, trans
import torch
from input_matching import read_sample_list, require_chromosomes, require_same_samples, require_unique

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common.phenotype_ids import phenotype_groups, read_phenotype_groups

parser = argparse.ArgumentParser(description="Run tensorQTL from command line but with extra options")
parser.add_argument("geno_prefix")
parser.add_argument("expression")
parser.add_argument("output", help="Output file path, or, for cis_nominal mode, output files prefix (with no directories)")
parser.add_argument("--covariates", help="Covariates file")
parser.add_argument("--samples", help="One-column manifest sample list. Defaults to the phenotype sample columns.")
parser.add_argument("--cis_output", help="For cis_independent mode, output of tensorQTL in cis mode")
parser.add_argument("--groups", help="File with phenotype groups if applicable")
parser.add_argument("--window", type=int, default=1000000, help="cis-window size, default 1000000")
parser.add_argument("--output_dir", help="For cis_nominal mode, output directory")
parser.add_argument("--min_allele_count", type=int, default=10, help="Minimum allele count used to derive the MAF filter. Default 10. Set to 0 to disable when --maf_threshold is not provided.")
parser.add_argument("--maf_threshold", type=float, help="Fixed MAF threshold. Overrides --min_allele_count if provided.")
parser.add_argument("--mode", required=True, help="Run mode: currently cis, cis_independent, cis_nominal, genome_wide, or trans. genome_wide runs `map_trans` without removing cis-variants, returning all associations with p<1e-5. trans does the same but removes all pairs with TSS distance < 5 Mb. All modes use the configured MAF threshold.")
args = parser.parse_args()


def effective_maf_threshold(n_samples, min_allele_count, maf_threshold):
    if maf_threshold is not None:
        return maf_threshold
    if min_allele_count <= 0:
        return 0
    return min_allele_count / (2 * n_samples)


# Check for rpy2 and qvalue packages first, since otherwise tensorQTL will do
# all the eQTL mapping and then fail.
_ = importr("qvalue")

if torch.cuda.is_available():
    print(f'  * using GPU ({torch.cuda.get_device_name(torch.cuda.current_device())})')
else:
    print('  * WARNING: using CPU!')
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

if args.output_dir is not None:
    assert args.mode == 'cis_nominal'

pheno, pheno_pos = tensorqtl.read_phenotype_bed(args.expression)
phenotype_groups(pheno.index, args.expression)
bed_samples = pheno.columns.tolist()
if args.expression.endswith(('.bed', '.bed.gz')):
    open_bed = gzip.open if args.expression.endswith('.gz') else open
    with open_bed(args.expression, 'rt') as handle:
        bed_samples = handle.readline().rstrip('\r\n').split('\t')[4:]
expected_samples = read_sample_list(args.samples) if args.samples is not None else bed_samples
require_same_samples(expected_samples, bed_samples, args.expression)
if not expected_samples:
    raise ValueError(f'No sample columns in {args.expression}')
if args.covariates is not None:
    with open(args.covariates) as handle:
        covar_samples = handle.readline().rstrip('\r\n').split('\t')[1:]
    require_same_samples(expected_samples, covar_samples, args.covariates)
    covar = pd.read_csv(args.covariates, sep="\t", index_col=0).T
else:
    covar = None
pr = genotypeio.PlinkReader(args.geno_prefix)
require_unique(pr.sample_ids, f'{args.geno_prefix}.fam (PLINK IIDs)')
cohort = set(expected_samples)
missing = sorted(cohort - set(pr.sample_ids))
if missing:
    raise ValueError(f'Samples missing from genotypes: {missing}')
samples = [sample for sample in pr.sample_ids if sample in cohort]
variant_df = pr.bim.set_index('snp')[['chrom', 'pos']]
require_chromosomes(pheno_pos['chr'], variant_df['chrom'], args.expression)
genotype_df = pr.load_genotypes().loc[:, samples]
pheno = pheno.loc[:, samples]
if covar is not None:
    covar = covar.loc[samples]
maf_threshold = effective_maf_threshold(genotype_df.shape[1], args.min_allele_count, args.maf_threshold)
print(f'  * using MAF threshold {maf_threshold:.6g} ({genotype_df.shape[1]} samples)')
if args.groups is not None:
    groups = pd.Series(read_phenotype_groups(args.groups), dtype=str).loc[pheno.index]
else:
    groups = None

if args.mode == "cis":
    d = cis.map_cis(genotype_df, variant_df, pheno, pheno_pos, covar, group_s=groups, maf_threshold=maf_threshold, window=args.window, random_tiebreak=True)
    tensorqtl.calculate_qvalues(d, qvalue_lambda=0.85)
    d.to_csv(args.output, sep="\t", float_format="%.6g")
elif args.mode == "cis_independent":
    cis_df = pd.read_csv(args.cis_output, sep="\t", index_col=0)
    d = cis.map_independent(genotype_df, variant_df, cis_df, pheno, pheno_pos, covar, group_s=groups, maf_threshold=maf_threshold, window=args.window, random_tiebreak=True)
    d.to_csv(args.output, sep="\t", index=False, float_format="%.6g")
elif args.mode == "genome_wide":
    d = trans.map_trans(genotype_df, pheno, covariates_df=covar, maf_threshold=maf_threshold)
    d.to_csv(args.output, sep="\t", index=False, float_format="%.6g")
elif args.mode == "trans":
    d = trans.map_trans(genotype_df, pheno, covariates_df=covar, maf_threshold=maf_threshold)
    d = trans.filter_cis(d, pheno_pos, variant_df)
    d.to_csv(args.output, sep="\t", index=False, float_format="%.6g")
## trans-QTL permutation testing does not use phenotype groupings
# elif args.mode == "trans_perm":
#     trans_df = trans.map_trans(genotype_df, pheno, covariates_df=covar, return_r2=True)
#     trans_df = trans.filter_cis(trans_df, pheno_pos, variant_df)
#     perm_df = trans.map_permutations(genotype_df, covariates_df)
#     perm_output = trans.apply_permutations(perm_df, trans_df)
#     perm_output.to_csv(args.output, sep="\t", index=False, float_format="%.6g")
elif args.mode == "cis_nominal":
    assert args.output_dir is not None
    assert args.groups is None
    cis.map_nominal(genotype_df, variant_df, pheno, pheno_pos, args.output, covariates_df=covar,
                    group_s=None, maf_threshold=maf_threshold, window=args.window, output_dir=args.output_dir)
else:
    print("Mode not recognized.")
