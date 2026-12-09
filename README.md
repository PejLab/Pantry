# Pantry

Pantry (PAN-TRanscriptomic phenotYping) is a framework for generating multimodal transcriptomic phenotypes from RNA-Seq and applying them to genetic analyses. The goal is to make genetic analyses as easy to perform with a multitude of transcriptomic phenotype modalities as it is with gene expression alone.

**Contact us** if you have a method for an additional modality that you would like to add to Pantry. Your collaboration will result in authorship on a subsequent Pantry publication, and Pantry users will be instructed to cite your original study every time they use the results in a publication.

The guide below begins with software environment setup, followed by a run-through with a small example dataset to test the setup and demonstrate the overall structure, and finally descriptions of the code and expected file formats so you can run Pantry on real datasets.

## Setup

Clone or download the repository:

```sh
git clone https://github.com/PejLab/Pantry.git
```

Install dependencies for the phenotyping pipeline. [Miniconda](https://docs.conda.io/en/latest/miniconda.html) or [Miniforge](https://github.com/conda-forge/miniforge) is recommended for installation and management of these programs. A conda environment specification is provided in `phenotyping/environment.yml`:

```sh
cd Pantry/phenotyping
conda env create -n pantry --file environment.yml
conda activate pantry
```

If you want optional latent residual phenotypes via [LaDDR](https://www.biorxiv.org/content/10.64898/2026.02.20.707100v1), [download](https://github.com/PejLab/LaDDR) and install LaDDR in the same environment (example from sibling repo checkout):

```sh
cd ../LaDDR
pip install -e .
```

### Set up Snakemake

General guides to using the [Snakemake](https://snakemake.github.io/) workflow management system can be found online to learn its features. It can handle many execution needs such as threads, computational resources, and automatic cluster job submission. You can specify a profile that determines how steps get run (this is different from the Pantry project config files in `phenotyping/` and `pheast/`). Here is an example profile config for use on a computing cluster with slurm scheduling:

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

This uses snakemake v8 or higher and the `snakemake-executor-plugin-slurm` plugin. The `tensorqtl` steps should be run on GPU for reasonable runtime, so they are specified by name here to override the default resources. Adjust as needed for your cluster. Additional resources are specified within some of the snakemake rules, which are passed to slurm when those jobs are submitted. Alternatively, you can run snakemake on an interactive node.

## Multi-dataset projects

Use one project directory and one manifest for the two stages. Copy [the example manifest](project/example.yml) to `project.yml` in your project directory. Paths in the manifest are relative to that working directory. Use Snakemake 9.19 or later for the project entry points.

List each dataset once under `datasets`, with its sample list and any stage-specific settings. Samples must be unique within a dataset and can repeat across datasets. Configure common options under `phenotyping` and `pheast` using their usual config keys. A dataset’s stage-specific settings replace individual top-level options, including the entire mapping when overriding `modality_groups`, `modalities`, or `analyses`.

Run each stage from the project directory in its usual software environment. For example, with `PANTRY` set to the absolute path of the Pantry checkout:

```sh
snakemake -s "$PANTRY/project/phenotyping.smk" --configfile project.yml --profile slurm -np
snakemake -s "$PANTRY/project/phenotyping.smk" --configfile project.yml --profile slurm
# After phenotyping finishes, activate the Pheast environment.
snakemake -s "$PANTRY/project/pheast.smk" --configfile project.yml --profile slurm -np
snakemake -s "$PANTRY/project/pheast.smk" --configfile project.yml --profile slurm
```

By default each stage writes to `<stage>/<dataset>/intermediate/` and `<stage>/<dataset>/output/`. Pheast reads the corresponding phenotyping output by default, or you can set `phenotype_dir` to use existing BEDs. Each BED must have exactly the sample IDs specified for that dataset, and the genotype panel must contain them all. Target a particular output path to run a subset of the graph. Profile settings for threads and resources on ordinary rule names apply across datasets.

Generated reference files are shared in `phenotyping/reference/` by default. Set `intermediate_ref_dir` to reuse an existing compatible reference directory. Datasets using different genome FASTAs or GTFs need separate reference directories. STAR indexes are already separated by read length.

Each optional `splicing_groups` entry lists datasets that contribute junction counts to one LeafCutter discovery run. The group produces a refined cluster file and cluster-to-gene table in `phenotyping/splicing_groups/<group>/`. Each member quantifies its own samples against those clusters and applies its own mean-usage filter and normalization. A phenotype can therefore be present in just one tissue. Adding a member can change cluster membership and numbering for the entire group. Omit a dataset from the groups for independent splicing discovery and the original gene-mapping behavior.

For a local smoke test using the small rat fixtures, run `bash "$PANTRY/project/tests/prepare_rat.sh"` in an empty project directory. Place the `test_data_rat` and `test_data_rat_pheast` fixture directories under the checkout's gitignored `test_data/` directory, or pass their parent directory as the first argument. The script writes a manifest, two overlapping sample lists and links to the supplied alignments. Both datasets are subsets of the same rat fixture. Use the small split for phenotyping, Pheast covariates, genotype QC and a QTL dry-run. Association testing needs a larger cohort.

## Run on test data

Before running Pantry on your data, we recommend testing on our test data to ensure the software environment is set up and the pipeline can run successfully.

The test dataset for the phenotyping stage includes reads from 16 Geuvadis samples, subsetted to those that would map to the first 2 Mb of `chr1`. Download [test_input_phenotyping.tar.gz](https://www.dropbox.com/scl/fi/5c4yjrqji9catsazc8nxd/test_input_phenotyping.tar.gz?rlkey=jsppnzu4cdls9fp5z3xxm1i37&dl=0) to `/`, make sure there is no existing `input` directory with important files in it, and then try running Snakemake:

```sh
wget -O test_input_phenotyping.tar.gz "https://www.dropbox.com/scl/fi/5c4yjrqji9catsazc8nxd/test_input_phenotyping.tar.gz?rlkey=jsppnzu4cdls9fp5z3xxm1i37&dl=0"
tar -xzvf test_input_phenotyping.tar.gz
rm test_input_phenotyping.tar.gz
snakemake -j1 -n
```

The `-n` flag makes it a dry run, just printing which steps would run without executing them. If it does that successfully, remove the `-n` flag to actually run the pipeline. For any snakemake run where you'd need to submit large steps as jobs, add `--profile slurm` (using the name where you placed the config file above).

The second stage of Pantry, Pheast, applies the RNA phenotypes to downstream genetic analyses, and operates in its own project directory. For its dependencies, you can either make a `pheast` environment using `pheast/environment.yml`, or install those dependencies in the existing `pantry` environment.

You can then download and run test data for the Pheast stage. Since these genetic analyses can run into problems when run with too few samples, the test data for Pheast includes Pantry phenotypes for 200 genes for one non-grouped (`expression`) and one grouped (`alt_polyA`) modality, all on `chr1`, for 445 Geuvadis samples, along with their genotypes subsetted to `chr1`. Download [test_input_pheast.tar.gz](https://www.dropbox.com/scl/fi/5k2ybqyrtmjll2ig6nnxv/test_input_pheast.tar.gz?rlkey=yzybnhb60b3yxoebrhsoaoumz&dl=0) to Pheast (or your copy of that directory), make sure there is no existing `input` directory with important files in it, and then try running Snakemake:

```sh
cd ../pheast
wget -O test_input_pheast.tar.gz "https://www.dropbox.com/scl/fi/5k2ybqyrtmjll2ig6nnxv/test_input_pheast.tar.gz?rlkey=yzybnhb60b3yxoebrhsoaoumz&dl=0"
tar -xzvf test_input_pheast.tar.gz
rm test_input_pheast.tar.gz
snakemake -j1 -n
```

## Description

Consult these descriptions of the Pantry code and expected file formats to run Pantry on your data.

### Code

The `phenotyping/` directory is a template for phenotyping one dataset (e.g. tissue). To run Pantry on a dataset, copy the contents of `phenotyping/` to a new directory that you can write to. Your project directory now contains all the data processing code, so that if you modify it or add custom modalities, you have a record of it that stays with the results and is not automatically changed by Pantry updates or your other Pantry runs. The `pheast/` template directory works similarly for the second stage of the pipeline.

Currently Pantry generates RNA phenotypes for eight core modalities, grouped into six Snakemake modules in `steps/` that run the following tools:

- `alt_TSS_polyA.smk`: Alternative TSS and polyA site usage, quantified using [txrevise](https://github.com/kauralasoo/txrevise) followed by [kallisto](https://pachterlab.github.io/kallisto/).
- `expression.smk`: Gene expression and isoform ratio, quantified using [kallisto](https://pachterlab.github.io/kallisto/). Isoform-level abundances are summed per gene to get gene expression abundances. The same isoform-level abundances are normalized per gene to get isoform proportions.
- `intron_retention.smk`: Retained intron PSI, quantified using [MAJIQ](https://majiq.biociphers.org/) with `--all-introns`.
- `RNA_editing.smk`: RNA editing, quantified using [`samtools mpileup`](https://www.htslib.org/doc/samtools-mpileup.html) with a pre-defined set of edit sites, plus subsequent processing to get edit ratios.
- `splicing.smk`: Intron excision ratio, quantified using [RegTools](https://regtools.readthedocs.io/en/latest/) followed by [leafCutter](https://davidaknowles.github.io/leafcutter/).
- `stability.smk`: RNA stability, quantified using [Subread featureCounts](http://subread.sourceforge.net/) to count reads from constitutive exons and all introns and using their ratio.

Snakemake looks at the inputs and outputs for each rule and figures out the order and number of times to run each step. Pantry includes sensible defaults for this set of tools, but you can edit the commands and add new modalities.

Pantry also includes an optional LaDDR add-on in `steps/laddr.smk` to generate latent residual phenotypes (`latent_residual`) after the standard Pantry modalities are normalized. This workflow:

- converts Pantry BAM files to bigWig coverage (`bamCoverage`)
- runs `laddr setup`, `laddr binning` (or links existing bins), `laddr coverage`, `laddr fit`, and `laddr transform`
- converts LaDDR output to BED and applies Pantry normalization

![Phenotyping pipeline diagram](phenotyping/diagram_steps.png)

### Config file

The config file is a file in YAML format specifying general parameters, input files, and modalities to generate. `phenotyping/` includes a default config, which is for the above example dataset above, and must be customized for your data:

```yaml
## Raw RNA-Seq data
paired_end: True
read_length: 75
fastq_dir: input/fastq
fastq_map: input/fastq_map.txt
...
```

An optional top-level `laddr:` section enables latent residual phenotypes. Key options include:

- `enabled`: turn LaDDR integration on/off.
- `regress_modalities`: normalized Pantry modalities to regress out during `laddr coverage`.
- `use_existing_bins`: if `true`, link existing `info/` and `gene_bins/`; otherwise run `laddr setup` + `laddr binning`.
- `project_dir`: where LaDDR intermediate files are stored (default `intermediate/laddr`).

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

The phenotyping stage will result in phenotype tables (RNA phenotypes x samples) in `output/unnorm/`, and normalized versions directly in `output/`.

If LaDDR is enabled, additional files are produced:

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

The second stage of Pantry, Pheast, runs downstream genetic analyses such as mapping cis-QTLs and generating TWAS models, on all of the phenotypes generated by Pantry. At this stage, details and files for raw sequencing data, reference data, and phenotyping tools are no longer needed, while genotypes and multiple downstream analyses are now employed. Thus the Pheast stage has its own template directory that is similar in structure to the phenotyping stage, with a config file, snakefiles, and scripts. The phenotyping outputs (BED files and phenotype groups) can be used in place or transfered to a different computer to run Pheast.

![Pheast pipeline diagram](pheast/diagram_steps.png)

#### Combined-modality cis-QTL mapping

`tensorqtl` has a mode to find conditionally independent cis-QTLs per gene. This can handle data with multiple phenotypes per gene, preventing redundant cis-sQTLs, for example. By combining phenotypes across all modalities into one table and one phenotype groups file, conditionally independent cis-QTL mapping will avoid redundant cis-QTLs across modalities too. A script, `combine_modalities.sh`, is provided to combine phenotype tables into a 'cross_modality' modality. Add (or uncomment) 'cross_modality' to the modality list in the Pheast config, and run `tensorqtl` in the same way as for other grouped phenotype data.

#### Matching phenotypes to genotypes

For multi-tissue datasets like GTEx where RNA-seq samples have IDs that differ from individual IDs, a script is provided to make the RNA phenotypes compabible with the genotypes. It loads the phenotypes produced in the phenotyping stage, and has several functions, all optional:

- If a sample ID to individual ID map (tab-delimited, no header) is provided:
  - The samples in the phenotype files will be subsetted to those present in the map.
  - The sample IDs in the header will be replaced with individual IDs.
  - The script checks for replicates from the same individual, and if so, throws an error.
- If a file listing individual IDs is provided:
  - The individuals will be subsetted to those in the list.

```sh
cd pheast
./scripts/prepare_phenotypes.py \
    --indir ../phenotyping/output/ \
    --outdir input/phenotypes/ \
    --map input/sample_map.txt \
    --individuals input/individuals.txt
```

It is recommended to run the script before executing the Pheast snakemake workflow to prepare your phenotype files and save to `input/phenotypes/`. The script is not necessary for the example data, since different inputs for phenotyping and Pheast are provided.

#### Pheast output files

TWAS batch workers automatically limit OpenBLAS, OpenMP, MKL, BLIS, and Accelerate to one thread per subprocess; `twas_threads` controls the number of phenotypes fitted concurrently. No shell environment settings are needed. Each phenotype's wall time, including input preparation and cleanup but excluding time queued for a worker, is recorded in `elapsed_seconds` in the batch status table. A sibling `<batch_start>_<batch_end>.timings.tsv` table is updated atomically after every completed phenotype, including scientific skips and failures, so completed timings remain available when a batch fails or is interrupted. An interrupted phenotype has no completed timing.

Pheast will generate, in its own `output/` directory, results in their typical formats, including cis-QTL files directly from `tensorqtl` and TWAS transcriptomic models in the same compressed archive format as the [models provided in the FUSION documentation](http://gusevlab.org/projects/fusion/#download-pre-computed-predictive-models).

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
