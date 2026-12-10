import csv
import gzip
import subprocess
from pathlib import Path

import pytest


SNAKEFILE = Path(__file__).resolve().parents[2] / "workflow/pheast.smk"


def test_genotype_qc_uses_each_dataset_cohort(tmp_path):
    pytest.importorskip("pandas_plink")
    # PLINK genotypes for three variants and five individuals, in FAM order.
    encode = {0: 0b00, None: 0b01, 1: 0b10, 2: 0b11}
    variants = [
        [1, None, None, 0, 0],
        [1, 0, 0, 2, 0],
        [None, None, None, 1, 1],
    ]
    bed_bytes = b"\x6c\x1b\x01" + bytes(
        sum(encode[call] << (2 * offset) for offset, call in enumerate(block))
        for genotypes in variants
        for block in (genotypes[:4], genotypes[4:])
    )
    (tmp_path / "panel.bed").write_bytes(bed_bytes)
    (tmp_path / "panel.bim").write_text("".join(f"1 v{i} 0 {i} A G\n" for i in range(1, 4)))
    (tmp_path / "panel.fam").write_text("".join(f"0 {i:03} 0 0 0 -9\n" for i in range(1, 6)))
    for dataset, samples in (("A", ["003", "001", "002"]), ("B", ["005", "004"])):
        (tmp_path / f"{dataset}.samples").write_text("\n".join(samples) + "\n")
        phenotypes = tmp_path / dataset
        phenotypes.mkdir()
        with gzip.open(phenotypes / "expression.bed.gz", "wt") as handle:
            handle.write("#chr\tstart\tend\tphenotype_id\t" + "\t".join(samples) + "\n")
            handle.write("1\t0\t1\texpression~gene\t" + "\t".join(["1"] * len(samples)) + "\n")
    (tmp_path / "project.yml").write_text("""\
datasets:
  A:
    samples_file: A.samples
    pheast: {phenotype_dir: A}
  B:
    samples_file: B.samples
    pheast: {phenotype_dir: B}
pheast:
  geno_prefix: panel
  qtl_min_allele_count: 2
  modalities:
    expression: {grouped: false}
  analyses:
    qtl:
      files: ['{modality}.cis_qtl.txt.gz']
""")
    reports = [f"pheast/{dataset}/output/qtl/genotype_qc.tsv" for dataset in ("A", "B")]
    subprocess.run(
        ["snakemake", "-s", str(SNAKEFILE), "--configfile", "project.yml", "--cores", "1", *reports],
        cwd=tmp_path, check=True,
    )
    summaries = []
    for path in reports:
        with (tmp_path / path).open() as handle:
            summaries.append({row["stat"]: float(row["value"]) for row in csv.DictReader(handle, delimiter="\t")})
    a, b = summaries
    assert a["n_samples"] == 3
    assert a["maf_threshold"] == pytest.approx(1 / 3, abs=1e-6)
    assert a["variants_with_no_calls"] == 1
    assert a["variants_below_maf_threshold"] == 1
    assert a["fraction_below_maf_threshold"] == 0.5
    assert a["variants_below_min_allele_count"] == 2
    assert a["max_missingness"] == 1
    assert b["n_samples"] == 2
    assert b["maf_threshold"] == 0.5
    assert b["variants_with_no_calls"] == 0
    assert b["variants_below_maf_threshold"] == 1
    assert b["fraction_below_maf_threshold"] == pytest.approx(1 / 3, abs=1e-6)
    assert b["variants_below_min_allele_count"] == 1
    assert b["max_missingness"] == 0
