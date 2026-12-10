# Pantry

Pantry (PAN-TRanscriptomic phenotYping) is a framework for generating multimodal transcriptomic phenotypes from RNA-Seq and applying them to genetic analyses. The goal is to make genetic analyses as easy to perform with a multitude of transcriptomic phenotype modalities as it is with gene expression alone.

**Contact us** if you have a method for an additional modality that you would like to add to Pantry. Your collaboration will result in authorship on a subsequent Pantry publication, and Pantry users will be instructed to cite your original study every time they use the results in a publication.

## Quick start

Use a Pantry checkout for workflow code and a separate analysis directory for `project.yml`, inputs, and outputs. The same procedure works for one or more datasets. Under `workflow/`, `phenotyping.smk` and `pheast.smk` are the two entry points. The stage subdirectories contain their rules, scripts, and environments.

### Install Pantry

Clone or download the repository and set `PANTRY` to its absolute path. The environments require Snakemake 9.19 or later. You can create them with [Miniforge](https://github.com/conda-forge/miniforge) or [Miniconda](https://docs.conda.io/en/latest/miniconda.html).

```sh
git clone https://github.com/PejLab/Pantry.git
PANTRY="$(cd Pantry && pwd)"
conda env create --file "$PANTRY/workflow/phenotyping/environment.yml"
conda env create --file "$PANTRY/workflow/pheast/environment.yml"
```

For optional [LaDDR latent residual phenotypes](https://www.biorxiv.org/content/10.64898/2026.02.20.707100v1), [download LaDDR](https://github.com/PejLab/LaDDR) and run `pip install -e /path/to/LaDDR` in the `pantry` environment. For reproducibility, record the Pantry commit and software environments with your analysis. Commit any project-specific workflow edits to a branch or fork and use that revision for reruns.

### Configure and run one dataset

Create an analysis directory, then copy the [single-dataset manifest](examples/single_dataset.yml) into it. Edit the sample list, input paths, and stage settings for your data. The example uses `Liver` as the dataset name. Relative paths in the manifest are resolved from the analysis directory.

```sh
mkdir my-analysis
cd my-analysis
cp "$PANTRY/examples/single_dataset.yml" project.yml

conda activate pantry
snakemake -s "$PANTRY/workflow/phenotyping.smk" --configfile project.yml --profile slurm

conda activate pheast
snakemake -s "$PANTRY/workflow/pheast.smk" --configfile project.yml --profile slurm
```

Run Pheast after phenotyping finishes. Add `-n` for a dry run, or target a specific output path to run a subset of a stage. To run locally, replace `--profile slurm` with `--cores N`, using the available core count.

Each stage writes to `<stage>/<dataset>/intermediate/` and `<stage>/<dataset>/output/`. Pheast reads the corresponding phenotyping outputs or uses prepared BEDs at `phenotype_dir` if you set it. You can run either stage on its own with a manifest containing `datasets` and that stage’s settings. Pheast needs the BEDs in place even for a dry run. Each BED must have exactly the sample IDs in the Pheast sample list, and the project’s shared genotype panel must contain them all.

### Add more datasets

See the [multi-dataset manifest](examples/multi_dataset.yml) for an example with two tissues. List each dataset under `datasets` with its `samples_file`. Sample IDs must be unique within each dataset and may repeat across datasets. Configure modalities and analyses once in the top-level stage sections. Under `datasets.<dataset>.phenotyping`, you can override `samples_file`, `fastq_map`, `fastq_dir`, `read_length`, or `paired_end`. Under `datasets.<dataset>.pheast`, you can override `samples_file` or `phenotype_dir`.

Phenotyping datasets in a project share a genome FASTA and GTF. Generated reference files go in `phenotyping/reference/` unless you set `intermediate_ref_dir`. Each distinct read length uses a separate STAR index.

Each optional `splicing_groups` entry lists datasets whose junction counts contribute to one LeafCutter discovery run. The group writes a refined cluster file and cluster-to-gene table under `phenotyping/splicing_groups/<group>/`. Each member quantifies its own samples against those clusters and applies its own mean-usage filter and normalization. A phenotype can therefore be present in just one tissue. Adding a member can change cluster membership and numbering for the entire group. Datasets outside the groups use independent splicing discovery.

### Configure Slurm

The Pantry manifest describes inputs and scientific settings. A [Snakemake profile](https://snakemake.github.io/) sets execution defaults such as memory, threads, and cluster scheduling. The example below uses the `snakemake-executor-plugin-slurm` plugin. Adjust the partition and account names for your cluster.

`~/.config/snakemake/slurm/config.yaml`:

```yaml
executor: slurm
default-resources:
  runtime: "4h"
  mem_mb: 8000
  slurm_partition: "our-cpu-partition"
  slurm_account: "our-cpu-account"
set-resources:
  tensorqtl_cis:
    slurm_partition: "our-gpu-partition"
    slurm_account: "our-gpu-account"
    slurm_extra: "'--gres=gpu:1'"
  tensorqtl_cis_independent:
    slurm_partition: "our-gpu-partition"
    slurm_account: "our-gpu-account"
    slurm_extra: "'--gres=gpu:1'"
  tensorqtl_trans:
    slurm_partition: "our-gpu-partition"
    slurm_account: "our-gpu-account"
    slurm_extra: "'--gres=gpu:1'"
use-conda: true
latency-wait: 60
max-jobs-per-timespan: "1/1s"
max-status-checks-per-second: 5
```

The example assigns tensorQTL rules to GPU nodes. Snakemake lists jobs for all datasets under the same rule name, so a profile setting for `tensorqtl_cis` applies across datasets.

## Run the Geuvadis examples

Use the Geuvadis example data to check your Pantry installation. The two archives use different sample sets, so unpack each into its own analysis directory. Each archive supplies the `input/` directory expected by its manifest.

### Phenotyping

The phenotyping example contains RNA-seq reads from 16 samples, restricted to reads mapping to the first 2 Mb of `chr1`. Save the downloaded archive as `example_input_phenotyping.tar.gz` in an empty analysis directory. [Download phenotyping example data](https://www.dropbox.com/scl/fi/4i0fg4c3nyjsm18ni15q6/example_input_phenotyping.tar.gz?rlkey=mj5rvuk3m0c2t0j8qbgysgce6&st=g1wbqfw0&dl=0)

```sh
tar -xzf example_input_phenotyping.tar.gz
cp "$PANTRY/examples/example_input_phenotyping.yml" project.yml
conda activate pantry
snakemake -s "$PANTRY/workflow/phenotyping.smk" --configfile project.yml --cores 1 -n
```

### Pheast

The Pheast example contains prepared phenotypes and `chr1` genotypes for 445 samples, which supports LD pruning and gives enough power to detect some cis-QTLs. Save the downloaded archive as `example_input_pheast.tar.gz` in a second empty analysis directory. [Download Pheast example data](https://www.dropbox.com/scl/fi/apex7knpxiyp1x7fy2g2q/example_input_pheast.tar.gz?rlkey=wc2iaslac1avlnyq6p44f38dh&st=rjt3vqir&dl=0)

```sh
tar -xzf example_input_pheast.tar.gz
cp "$PANTRY/examples/example_input_pheast.yml" project.yml
conda activate pheast
snakemake -s "$PANTRY/workflow/pheast.smk" --configfile project.yml --cores 1 -n
```

Remove `-n` to execute either workflow. To run on a cluster, replace `--cores 1` with `--profile slurm` using the profile described above.

### Developer fixtures and scripts

The checkout's ignored `examples/data/` directory can hold local archives and unpacked analyses. To rebuild the Geuvadis archives from the full source data, run the preparation scripts in separate empty build directories. The phenotyping script takes the paired-end FASTQ map, indexed BAMs with chromosome `1`, the GRCh38 FASTA, the Ensembl 106 GTF, and the RNA editing site BED. The Pheast script takes indexed phenotype BEDs and their group tables, the sample list, the PLINK genotype prefix, and the LD SNP list.

```sh
bash "$PANTRY/examples/scripts/prepare_geuvadis_phenotyping.sh" FASTQ_DIR FASTQ_MAP BAM_DIR GENOME_FASTA ANNOTATION_GTF EDIT_SITES_BED
bash "$PANTRY/examples/scripts/prepare_geuvadis_pheast.sh" PHENOTYPE_DIR SAMPLES_FILE PLINK_PREFIX LD_SNP_LIST
```

The local rat test fixture exercises joint splicing with an overlapping sample ID across datasets. Store the fixture files in `examples/data/rat_phenotyping/input/` and `examples/data/rat_pheast/input/`. Run `bash "$PANTRY/tests/prepare_rat.sh"` in an empty analysis directory to generate `project.yml`, write the sample lists under `input/`, and link the alignments. If the fixture directories are stored elsewhere, pass their common parent to the script. Run phenotyping before a Pheast dry run so each dataset has a splicing BED.

To render a rule graph, run `bash "$PANTRY/examples/scripts/pipeline_diagram.sh" phenotyping --cores 1` from the phenotyping analysis directory. Use `pheast` from the Pheast analysis directory with the phenotype BEDs in place. The script writes `phenotyping_diagram.png` or `pheast_diagram.png` and requires Graphviz.

## Description

Consult these descriptions of the Pantry code and expected file formats to run Pantry on your data.

### Code

Currently Pantry generates RNA phenotypes for eight core modalities, grouped into six Snakemake rule files in `workflow/phenotyping/steps/` that run the following tools:

- `alt_TSS_polyA.smk`: Alternative TSS and polyA site usage, quantified using [txrevise](https://github.com/kauralasoo/txrevise) followed by [kallisto](https://pachterlab.github.io/kallisto/).
- `expression.smk`: Gene expression and isoform ratio, quantified using [kallisto](https://pachterlab.github.io/kallisto/). Isoform-level abundances are summed per gene to get gene expression abundances. The same isoform-level abundances are normalized per gene to get isoform proportions.
- `intron_retention.smk`: Retained intron PSI, quantified using [MAJIQ](https://majiq.biociphers.org/) with `--all-introns`.
- `RNA_editing.smk`: RNA editing, quantified using [`samtools mpileup`](https://www.htslib.org/doc/samtools-mpileup.html) with a pre-defined set of edit sites, plus subsequent processing to get edit ratios.
- `splicing.smk`: Intron excision ratio, quantified using [RegTools](https://regtools.readthedocs.io/en/latest/) followed by [leafCutter](https://davidaknowles.github.io/leafcutter/).
- `stability.smk`: RNA stability, quantified using [Subread featureCounts](http://subread.sourceforge.net/) to count reads from constitutive exons and all introns and using their ratio.

Snakemake looks at the inputs and outputs for each rule and figures out the order and number of times to run each step. Pantry includes sensible defaults for this set of tools, but you can edit the commands and add new modalities.

Pantry also includes an optional LaDDR add-on in `workflow/phenotyping/steps/laddr.smk` to generate latent residual phenotypes (`latent_residual`) after the standard Pantry modalities are normalized. This workflow:

- converts Pantry BAM files to bigWig coverage (`bamCoverage`)
- runs `laddr setup`, `laddr binning` (or links existing bins), `laddr coverage`, `laddr fit`, and `laddr transform`
- converts LaDDR output to BED and applies Pantry normalization

![Phenotyping pipeline diagram](workflow/phenotyping/diagram_steps.png)

### Config file

The Geuvadis example manifests show additional settings for each stage. [Phenotyping](examples/example_input_phenotyping.yml) · [Pheast](examples/example_input_pheast.yml)

Add `laddr` under `phenotyping` to enable latent residual phenotypes. Key options include:

- `enabled`: turn LaDDR integration on/off.
- `regress_modalities`: normalized Pantry modalities to regress out during `laddr coverage`.
- `use_existing_bins`: if `true`, link existing `info/` and `gene_bins/`; otherwise run `laddr setup` + `laddr binning`.
- `project_dir`: where LaDDR intermediate files are stored (default `phenotyping/<dataset>/intermediate/laddr`).

### Input files

Some phenotypes are extracted from raw sequences (e.g. using kallisto), while others are extracted from aligned reads. Pantry input sequences must be in FASTQ format. If you only have BAM files, you can extract FASTQ from them, e.g. using [`run_SamToFastq.py`](https://github.com/broadinstitute/gtex-pipeline/blob/master/rnaseq/src/run_SamToFastq.py).

Pantry will generate its own BAM files from the FASTQ files using the reference files. The sequences themselves will be removed from the new BAM files, so they will be smaller than typical BAM files. If you are sure your existing BAM files are compatible with the reference files, you can symlink to them in intermediate directory, named as expected by the pipeline (either as the STAR output or the final, shrunken BAM files), and update the timestamps to avoid re-running the alignment step. **Do NOT** put any important external files into the intermediate directory, as they could be deleted or overwritten.

#### FASTQ sample map

A file containing FASTQ file paths and the name of the sample they map to, separated by tabs, with no header. The paths should be relative to the `fastq_dir` specified in the config file, which itself is relative to the project directory.

Example for single-end reads:

```
batch1/sampleA_run1.fastq.gz	sampleA
batch1/sampleA_run2.fastq.gz	sampleA
batch2/sampleA_run3.fastq.gz	sampleA
batch1/sampleB_run1.fastq.gz	sampleB
...
```

Example for paired-end reads:

```
batch1/sampleA_run1_1.fastq.gz	batch1/sampleA_run1_2.fastq.gz	sampleA
batch1/sampleA_run2_1.fastq.gz	batch1/sampleA_run2_2.fastq.gz	sampleA
batch2/sampleA_run3_1.fastq.gz	batch2/sampleA_run3_2.fastq.gz	sampleA
batch1/sampleB_run1_1.fastq.gz	batch1/sampleB_run1_2.fastq.gz	sampleB
...
```

FASTQ files must be compressed (decompressible with `zcat`) unless you modify the `STAR` command to handle uncompressed files. Multiple FASTQ files (or paired-end file pairs) can be provided for each sample and the reads will be combined into one BAM file per sample.

If your dataset includes both single-end and paired-end samples, the FASTQ map will have some rows with two paths (plus sample ID) and some with one path (plus sample ID). The endedness of each sample is determined by the number of paths and will be run accordingly. Omit `paired_end` from the config so that it doesn't enforce a single endedness. If a sample has multiple FASTQ files (or paired-end file pairs), they must all have the same endedness.

#### Sample list

This file, whose path is specified in the config file, is the list of samples to include in the phenotyping stage. It contains a single column of sample IDs, no header. Any samples in the FASTQ sample map that are not in this list will be ignored.

#### Reference genome and annotations

- The FASTA file for a reference genome, e.g. `Homo_sapiens.GRCh38.dna.primary_assembly.fa`.
- A GTF file containing the gene, exon, and other annotations, compatible with the supplied reference genome (e.g., same chromosome names). For example, `Homo_sapiens.GRCh38.113.chr.gtf`. Pantry has been most extensively tested with Ensembl annotations, but it should work with GTFs from other sources such as Gencode or RefSeq. Any desired quality filtering should be done beforehand.
- For RNA editing only: A BED file (including at least the first six standard columns) containing the edit sites to quantify. The edit site ID should be unique and consistent with the reference genome. The names in the fourth column are not used, as site IDs will be generated from the coordinates.

### Phenotype files

The phenotyping stage will result in phenotype tables (RNA phenotypes x samples) in `phenotyping/<dataset>/output/unnorm/`, and normalized versions directly in `phenotyping/<dataset>/output/`.

If LaDDR is enabled, the dataset directory also contains:

- `output/unnorm/latent_residual.bed`
- `output/latent_residual.bed.gz`
- `output/latent_residual.bed.gz.tbi`
- `output/latent_residual.phenotype_groups.txt`

The [BED](https://genome.ucsc.edu/FAQ/FAQformat.html#format1) files include four annotation columns, `chr`, `start`, `end`, and `phenotype_id`, followed by one column per sample containing the phenotype values. There may be one phenotype per gene (e.g. expression) or multiple (e.g. splicing), but in either case the coordinates indicate the transcription start site of the phenotype's gene. This ensures that the same cis-window variants are tested for all phenotypes of the same gene.

```
#chr	start	end	phenotype_id	HG00315	HG00106	NA18489
1	29569	29570	ENSG00000227232__1_17055_17233_clu_1_-	0.671533	0.654321	0.673716
1	29569	29570	ENSG00000227232__1_17055_17606_clu_1_-	0.0340633	0.037037	0.0241692
1	29569	29570	ENSG00000227232__1_17368_17606_clu_1_-	0.294404	0.308642	0.302115
1	778668	778669	ENSG00000228327__1_729804_729898_clu_2_-	0.275362	0.203125	0.247748
1	778668	778669	ENSG00000228327__1_729804_733307_clu_2_-	0.362319	0.265625	0.166667
1	778668	778669	ENSG00000228327__1_729804_736713_clu_2_-	0	0.234375	0.0765766
1	778668	778669	ENSG00000228327__1_733213_733307_clu_2_-	0	0	0.238739
1	778668	778669	ENSG00000228327__1_736619_736713_clu_2_-	0.224638	0.296875	0.175676
1	778668	778669	ENSG00000228327__1_736619_740129_clu_2_-	0.137681	0	0.0945946
...
```

For modalities in which multiple phenotypes are produced per gene (e.g., splice junctions), a file is produced that specifies which gene each phenotype belongs to. This is used by tensorQTL for grouped testing:

```
ENSG00000227232__1_17055_17233_clu_4_-	ENSG00000227232
ENSG00000227232__1_17055_17606_clu_4_-	ENSG00000227232
...
ENSG00000227232__1_18379_24738_clu_5_-	ENSG00000227232
ENSG00000279457__1_187577_187755_clu_6_-	ENSG00000279457
ENSG00000279457__1_187577_188130_clu_6_-	ENSG00000279457
...
```

### Pheast

Pheast runs downstream genetic analyses such as cis-QTL mapping and TWAS weight training. It takes genotypes, phenotype BEDs, and grouping files for grouped modalities as inputs. To run it elsewhere, transfer those inputs and the sample list, then set their paths in the manifest.

![Pheast pipeline diagram](workflow/pheast/diagram_steps.png)

#### Combined-modality cis-QTL mapping

`tensorqtl` has a mode to find conditionally independent cis-QTLs per gene. This can handle data with multiple phenotypes per gene, preventing redundant cis-sQTLs, for example. By combining phenotypes across all modalities into one table and one phenotype groups file, conditionally independent cis-QTL mapping will avoid redundant cis-QTLs across modalities too. The script `workflow/phenotyping/scripts/combine_modalities.sh` is provided to combine phenotype tables into a 'cross_modality' modality. Add (or uncomment) 'cross_modality' under `pheast.modalities` in the manifest, and run `tensorqtl` in the same way as for other grouped phenotype data.

#### Matching phenotypes to genotypes

For multi-tissue datasets like GTEx where RNA-seq samples have IDs that differ from individual IDs, a script is provided to make the RNA phenotypes compatible with the genotypes. It loads the phenotypes produced in the phenotyping stage, and has several functions, all optional:

- If a sample ID to individual ID map (tab-delimited, no header) is provided:
  - The samples in the phenotype files will be subsetted to those present in the map.
  - The sample IDs in the header will be replaced with individual IDs.
  - The script checks for replicates from the same individual, and if so, throws an error.
- If a file listing individual IDs is provided:
  - The individuals will be subsetted to those in the list.

```sh
python "$PANTRY/workflow/pheast/scripts/prepare_phenotypes.py" \
    --indir phenotyping/Liver/output/ \
    --outdir input/phenotypes/ \
    --map input/sample_map.txt \
    --individuals input/individuals.txt
```

Run this from the analysis directory before launching Pheast. Set the dataset’s `pheast.phenotype_dir` to `input/phenotypes/` and its `pheast.samples_file` to the list of individual IDs in the prepared BEDs. The Geuvadis Pheast example archive already contains prepared inputs.

#### Pheast output files

TWAS batch workers automatically limit OpenBLAS, OpenMP, MKL, BLIS, and Accelerate to one thread per subprocess; `twas_threads` controls the number of phenotypes fitted concurrently. No shell environment settings are needed. Each phenotype's wall time, including input preparation and cleanup but excluding time queued for a worker, is recorded in `elapsed_seconds` in the batch status table. A sibling `<batch_start>_<batch_end>.timings.tsv` table is updated atomically after every completed phenotype, including scientific skips and failures, so completed timings remain available when a batch fails or is interrupted. An interrupted phenotype has no completed timing.

Pheast will generate, in `pheast/<dataset>/output/`, results in their typical formats, including cis-QTL files directly from `tensorqtl` and TWAS transcriptomic models in the same compressed archive format as the [models provided in the FUSION documentation](http://gusevlab.org/projects/fusion/#download-pre-computed-predictive-models).

## Citing

Munro, D., Ehsan, N., Esmaeili-Fard, S.M., Gusev, A., Palmer, A.A., & Mohammadi, P. Multimodal analysis of RNA sequencing data powers discovery of complex trait genetics. Nat Commun 15, 10387 (2024). https://doi.org/10.1038/s41467-024-54840-8

If you run Pantry and use the results in a publication, you should also cite the following publications for the components and modalities you used:

- Read mapping: [PMID: 23104886](https://pubmed.ncbi.nlm.nih.gov/23104886/)
- Alternative TSS and polyA: [PMID: 30618377](https://pubmed.ncbi.nlm.nih.gov/30618377/)
- Expression, isoform ratio: [PMID: 27043002](https://pubmed.ncbi.nlm.nih.gov/27043002/)
- Intron excision ratio (splicing): [PMID: 29229983](https://pubmed.ncbi.nlm.nih.gov/29229983/) and [PMID: 36949070](https://pubmed.ncbi.nlm.nih.gov/36949070/)
- Intron retention: [PMID: 36869033](https://pubmed.ncbi.nlm.nih.gov/36869033/)
- RNA editing: [PMID: 35922514](https://pubmed.ncbi.nlm.nih.gov/35922514/) and [PMID: 33590861](https://pubmed.ncbi.nlm.nih.gov/33590861/)
- RNA stability: [PMID: 26098447](https://pubmed.ncbi.nlm.nih.gov/26098447/) and [PMID: 24227677](https://pubmed.ncbi.nlm.nih.gov/24227677/)
- cis-heritability: [PMID: 21167468](https://pubmed.ncbi.nlm.nih.gov/21167468/)
- cis-QTL mapping: [PMID: 31675989](https://pubmed.ncbi.nlm.nih.gov/31675989/)
- TWAS weights: [PMID: 26854917](https://pubmed.ncbi.nlm.nih.gov/26854917/)
