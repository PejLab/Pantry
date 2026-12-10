"""Validate the identifiers used by Pheast analyses."""

from collections import Counter
from pathlib import Path


def require_unique(ids, source):
    duplicates = sorted(value for value, count in Counter(ids).items() if count > 1)
    if duplicates:
        raise ValueError(f"Duplicate IDs in {source}: {duplicates}")


def require_same_samples(expected, observed, source):
    require_unique(observed, source)
    missing = sorted(set(expected) - set(observed))
    extra = sorted(set(observed) - set(expected))
    if missing or extra:
        raise ValueError(f"Sample IDs in {source} differ from the cohort. Missing: {missing}; extra: {extra}")


def read_sample_list(path):
    with Path(path).open() as handle:
        rows = [line.split() for line in handle]
    if not rows or any(len(row) != 1 for row in rows):
        raise ValueError(f"Expected one sample ID per line in {path}")
    samples = [row[0] for row in rows]
    require_unique(samples, path)
    return samples


def read_families(path):
    with Path(path).open() as handle:
        pairs = [tuple(line.split()[:2]) for line in handle]
    require_unique([iid for fid, iid in pairs], f"{path} (PLINK IIDs)")
    return {iid: fid for fid, iid in pairs}


def resolve_sample_ids(families, samples, source):
    require_unique(samples, source)
    missing = sorted(set(samples) - families.keys())
    if missing:
        raise ValueError(f"Samples from {source} missing from genotypes: {missing}")
    return [(families[iid], iid) for iid in samples]


def validate_plink_covariates(path, sample_ids):
    with Path(path).open() as handle:
        observed = [tuple(line.split()[:2]) for line in handle]
    require_same_samples(sample_ids, observed, path)


def require_chromosomes(phenotype_chromosomes, genotype_chromosomes, source):
    missing = sorted(set(phenotype_chromosomes) - set(genotype_chromosomes))
    if missing:
        raise ValueError(
            f"Chromosomes in {source} missing from genotypes: {missing}. "
            "Use matching chromosome labels or explicitly select the chromosomes to analyze."
        )
