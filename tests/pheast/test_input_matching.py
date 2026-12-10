import gzip
import runpy
import subprocess
import sys
from pathlib import Path

import pytest


SCRIPTS = Path(__file__).resolve().parents[2] / "workflow/pheast/scripts"
SNAKEFILE = SCRIPTS.parents[1] / "pheast.smk"


def test_pheast_chromosome_selection_and_duplicate_iids(tmp_path):
    (tmp_path / "samples.txt").write_text("002\n001\n")
    fam = tmp_path / "panel.fam"
    fam.write_text("familyA 001 0 0 0 -9\nfamilyB 002 0 0 0 -9\n")
    (tmp_path / "panel.bim").write_text("chr1 var1 0 10 A T\n")
    (tmp_path / "panel.bed").touch()
    with gzip.open(tmp_path / "expression.bed.gz", "wt") as handle:
        handle.write("#chr\tstart\tend\tphenotype_id\t001\t002\n"
                     "chr1\t9\t10\texpression~gene1\t1\t2\n"
                     "chr2\t19\t20\texpression~gene2\t2\t1\n")
    config_path = tmp_path / "project.yml"
    config = """\
datasets:
  Tissue:
    samples_file: samples.txt
pheast:
  geno_prefix: panel
  phenotype_dir: .
  modalities:
    expression: {grouped: false}
  analyses:
    heritability:
      files: ['{modality}.hsq.tsv']
"""
    config_path.write_text(config)
    command = ["snakemake", "-s", str(SNAKEFILE), "--configfile", str(config_path), "--cores", "1"]
    run = subprocess.run(command + ["-n"], cwd=tmp_path, capture_output=True, text=True)
    assert run.returncode != 0
    assert "missing from genotypes: ['chr2']" in run.stdout + run.stderr

    config_path.write_text(config + '  chromosomes: ["chr1"]\n')
    target = "pheast/Tissue/intermediate/selected_phenotypes/expression.bed.gz"
    subprocess.run(command + [target], cwd=tmp_path, check=True)
    with gzip.open(tmp_path / target, "rt") as handle:
        assert [line.split("\t")[0] for line in handle] == ["#chr", "chr1"]

    fam.write_text(fam.read_text() + "familyC 002 0 0 0 -9\n")
    run = subprocess.run(command + ["-n"], cwd=tmp_path, capture_output=True, text=True)
    assert run.returncode != 0
    assert "Duplicate IDs" in run.stdout + run.stderr


def test_heritability_uses_fam_ids_and_rejects_wrong_covariate_ids(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    geno = tmp_path / "panel"
    geno.with_suffix(".fam").write_text("fam02 002 0 0 0 -9\nfam01 001 0 0 0 -9\n")
    bed = tmp_path / "phenotypes.bed"
    bed.write_text("#chr\tstart\tend\tphenotype_id\t001\t002\nchr1\t99\t100\texpression~gene\t0.1\t0.2\n")
    samples = tmp_path / "samples"
    samples.write_text("002\n001\n")
    covar = tmp_path / "covar"
    covar.write_text("fam02\t002\t0.4\nfam01\t001\t0.3\n")
    output = tmp_path / "out.tsv"
    script = SCRIPTS / "heritability.py"
    monkeypatch.setattr(sys, "argv", [
        str(script), "--bed", str(bed), "--geno", str(geno), "--covar", str(covar),
        "--samples", str(samples), "--grm-dir", str(tmp_path), "--tmp-dir", str(tmp_path),
        "--output", str(output),
    ])
    calls = []

    def run(command, **kwargs):
        calls.append(command[0])
        if command[0] == "plink2":
            keep = Path(command[command.index("--keep") + 1])
            phenotypes = Path(command[command.index("--pheno") + 1])
            assert keep.read_text() == "fam01\t001\nfam02\t002\n"
            assert phenotypes.read_text() == "fam01\t001\t0.1\nfam02\t002\t0.2\n"

    monkeypatch.setattr(subprocess, "run", run)
    runpy.run_path(str(script))
    assert calls == ["plink2", "gcta64"]
    covar.write_text("wrong_fid\t002\t0.4\nfam01\t001\t0.3\n")
    with pytest.raises(ValueError, match="differ from the cohort"):
        runpy.run_path(str(script))
    assert calls == ["plink2", "gcta64"]


def test_phenotype_ids_and_groups_require_the_v2_format(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(SNAKEFILE.parent))
    from common.phenotype_ids import phenotype_groups, read_phenotype_groups

    junction = "splicing~GENE.2__NC_000001.11_20-30_minus"
    assert phenotype_groups([junction], "BED", "splicing") == {junction: "GENE.2"}
    assert phenotype_groups([junction, "expression~GENE.2"], "BED", "cross_modality") == {
        junction: "GENE.2", "expression~GENE.2": "GENE.2",
    }
    for invalid in ("GENE.2__chr1_20_30_clu_1_-", "splicing~GENE.2__chr1_20_30_clu_1_-", "expression~GENE.2"):
        with pytest.raises(ValueError, match="Invalid Pantry phenotype ID"):
            phenotype_groups([invalid], "BED", "splicing")
    with pytest.raises(ValueError, match="Duplicate Pantry phenotype ID"):
        phenotype_groups([junction, junction], "BED", "splicing")
    groups = tmp_path / "groups.tsv"
    groups.write_text(f"{junction}\tGENE.2\n")
    assert read_phenotype_groups(groups, "splicing") == {junction: "GENE.2"}
    groups.write_text("phenotype_id\tgene_id\n" + groups.read_text())
    with pytest.raises(ValueError, match="Invalid Pantry phenotype ID"):
        read_phenotype_groups(groups, "splicing")
