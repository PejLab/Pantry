"""Parse and validate Pantry phenotype IDs and group mappings."""

import argparse
import csv
from pathlib import Path
import re
import sys


ID_PATTERN = re.compile(r"(?P<modality>[^~\s/\\]+)~(?P<payload>[^~\s/\\]+)")
INTERVAL = r".+_\d+-\d+_(?:plus|minus|\.)"
FEATURE_PATTERNS = {
    "alt_TSS": r"grp[12]_.+",
    "alt_polyA": r"grp[12]_.+",
    "isoforms": r".+",
    "splicing": INTERVAL,
    "intron_retention": rf"{INTERVAL}_[st]",
    "RNA_editing": r"(?:.+_\d+|cluster_\d+)",
    "latent_residual": r"PC\d+",
}


def phenotype_gene(phenotype_id, source, modality=None):
    match = ID_PATTERN.fullmatch(phenotype_id) if isinstance(phenotype_id, str) else None
    if match:
        prefix, payload = match.groups()
        gene, separator, feature = payload.partition("__")
        feature_pattern = FEATURE_PATTERNS.get(prefix)
        if (
            prefix != "cross_modality"
            and (modality in (None, "cross_modality", prefix))
            and gene
            and (not separator or feature)
            and (prefix not in {"expression", "stability"} or not separator)
            and (feature_pattern is None or re.fullmatch(feature_pattern, feature))
        ):
            return gene
    raise ValueError(
        f"Invalid Pantry phenotype ID {phenotype_id!r} in {source}. "
        f"Expected {modality or 'modality'} phenotype IDs in modality~gene_id[__feature] format."
    )


def phenotype_groups(phenotype_ids, source, modality=None):
    groups = {}
    for phenotype_id in phenotype_ids:
        if phenotype_id in groups:
            raise ValueError(f"Duplicate Pantry phenotype ID {phenotype_id!r} in {source}")
        groups[phenotype_id] = phenotype_gene(phenotype_id, source, modality)
    return groups


def read_phenotype_groups(path, modality=None):
    with Path(path).open(newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    expected = phenotype_groups((phenotype_id for phenotype_id, gene in rows), path, modality)
    for phenotype_id, gene in rows:
        if gene != expected[phenotype_id]:
            raise ValueError(f"Wrong gene {gene!r} for phenotype ID {phenotype_id!r} in {path}")
    return expected


def main():
    parser = argparse.ArgumentParser(description="Read and validate a Pantry phenotype BED from standard input.")
    parser.add_argument("action", choices=["validate", "groups", "laddr"])
    parser.add_argument("--modality", required=True)
    args = parser.parse_args()
    header = next(sys.stdin)
    if args.action != "groups":
        sys.stdout.write(header)
    seen = set()
    for line in sys.stdin:
        row = line.rstrip("\r\n").split("\t")
        phenotype_id = row[3]
        gene = phenotype_gene(phenotype_id, "BED input", args.modality)
        if phenotype_id in seen:
            raise ValueError(f"Duplicate Pantry phenotype ID {phenotype_id!r} in BED input")
        seen.add(phenotype_id)
        if args.action == "groups":
            print(f"{phenotype_id}\t{gene}")
        elif args.action == "laddr":
            row[3] = phenotype_id.split("~", 1)[1]
            print("\t".join(row))
        else:
            sys.stdout.write(line)


if __name__ == "__main__":
    main()
