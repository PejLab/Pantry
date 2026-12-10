# Pantry

Pantry (PAN-TRanscriptomic phenotYping) is a framework for generating multimodal transcriptomic phenotypes from RNA-Seq and applying them to genetic analyses. The goal is to make genetic analyses as easy to perform with a multitude of transcriptomic phenotype modalities as it is with gene expression alone.

Pantry has two Snakemake workflows. Phenotyping turns RNA-seq reads into normalized phenotype tables. Pheast combines those tables or other prepared phenotypes with genotypes for cis-QTL mapping, cis-heritability estimation, and TWAS weight training. Snakemake uses the requested outputs and their dependencies to determine which rules to run. [Phenotyping workflow](workflow/phenotyping.smk) · [Pheast workflow](workflow/pheast.smk)

## Install Pantry

Clone or download the repository and set `PANTRY` to its absolute path. Both workflow environments include Snakemake 9.19 or later. You can create them with [Miniforge](https://github.com/conda-forge/miniforge) or [Miniconda](https://docs.conda.io/en/latest/miniconda.html).

```sh
git clone https://github.com/PejLab/Pantry.git
PANTRY="$(cd Pantry && pwd)"
conda env create --file "$PANTRY/workflow/phenotyping/environment.yml"
conda env create --file "$PANTRY/workflow/pheast/environment.yml"
```

Keep a record of the software environments used for your analysis. Commit any project-specific workflow edits to a branch or fork and use that revision for reruns.

### Choose where to run

For a local run, pass `--cores N` with the number of cores to use. For Slurm, pass `--profile slurm`. A [Snakemake profile](https://snakemake.github.io/) sets execution defaults such as memory, threads, and cluster scheduling. The example below uses the `snakemake-executor-plugin-slurm` plugin. Adjust the partition and account names for your cluster.

Save the profile as `~/.config/snakemake/slurm/config.yaml`.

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

Make sure the `majiq3` Conda environment is available for the intron retention rules.

The phenotyping example contains RNA-seq reads from 16 samples, restricted to reads mapping to the first 2 Mb of `chr1`. Save the downloaded archive as `example_input_phenotyping.tar.gz` in an empty analysis directory. [Download phenotyping example data](https://www.dropbox.com/scl/fi/4i0fg4c3nyjsm18ni15q6/example_input_phenotyping.tar.gz?rlkey=mj5rvuk3m0c2t0j8qbgysgce6&st=g1wbqfw0&dl=0)

```sh
tar -xzf example_input_phenotyping.tar.gz
cp "$PANTRY/examples/example_input_phenotyping.yml" project.yml
conda activate pantry
snakemake -s "$PANTRY/workflow/phenotyping.smk" --configfile project.yml --cores 1 --use-conda -n
```

### Pheast

The Pheast example contains prepared phenotypes and `chr1` genotypes for 445 samples, which supports LD pruning and gives enough power to detect some cis-QTLs. Save the v2.0.0 release asset as `example_input_pheast.tar.gz` in a second empty analysis directory. [Download Pheast example data](https://github.com/PejLab/Pantry/releases/download/v2.0.0/example_input_pheast.tar.gz)

```sh
tar -xzf example_input_pheast.tar.gz
cp "$PANTRY/examples/example_input_pheast.yml" project.yml
conda activate pheast
snakemake -s "$PANTRY/workflow/pheast.smk" --configfile project.yml --cores 1 -n
```

Remove `-n` to execute either workflow. To use the Slurm profile above, replace the local execution flags with `--profile slurm`.

## Run Pantry on your data

Keep workflow code in the Pantry checkout and use a separate analysis directory for your inputs, outputs, and `project.yml` manifest. Copy the [single-dataset manifest](examples/single_dataset.yml) as a starting point.

```sh
mkdir my-analysis
cd my-analysis
cp "$PANTRY/examples/single_dataset.yml" project.yml
```

Replace the example dataset name (`Liver`) and edit the input paths and settings. Relative paths are resolved from the analysis directory. Under `datasets`, set the dataset's `samples_file` to a single column of unique sample IDs without a header. Phenotyping uses only the listed samples from the FASTQ map. To configure more than one dataset, see [Run multiple datasets](#run-multiple-datasets).

You can run either workflow on its own with `datasets` and the corresponding stage section in the manifest. Both write working files to `<stage>/<dataset>/intermediate/` and results to `<stage>/<dataset>/output/`. Add `-n` to preview jobs or pass a specific output path to run the rules needed for that file.

When a workflow starts executing jobs, it writes a JSON record under `<stage>/provenance/` with the UTC start time, Pantry commit, and whether tracked files have uncommitted changes. Dry runs leave this directory untouched. If Git metadata is unavailable, the record uses `null` for unavailable fields. Each record describes one invocation, which may reuse outputs produced by an earlier revision.

## Phenotyping

![Phenotyping pipeline diagram](workflow/phenotyping/diagram_steps.png)

### Prepare phenotyping inputs

Some phenotypes are extracted from raw sequences (e.g. using kallisto), while others are extracted from aligned reads. Pantry input sequences must be in FASTQ format. If you only have BAM files, you can extract FASTQ from them, e.g. using [`run_SamToFastq.py`](https://github.com/broadinstitute/gtex-pipeline/blob/master/rnaseq/src/run_SamToFastq.py).

#### FASTQ sample map

Set `phenotyping.fastq_map` to a tab-delimited file with no header. Each row lists the FASTQ paths and the sample ID. Write the FASTQ paths relative to `phenotyping.fastq_dir`, and set `phenotyping.read_length` to the read length in bases for the STAR index.

For single-end reads, list one path followed by the sample ID.

```
batch1/sampleA_run1.fastq.gz	sampleA
batch1/sampleA_run2.fastq.gz	sampleA
batch2/sampleA_run3.fastq.gz	sampleA
batch1/sampleB_run1.fastq.gz	sampleB
...
```

For paired-end reads, list both paths followed by the sample ID.

```
batch1/sampleA_run1_1.fastq.gz	batch1/sampleA_run1_2.fastq.gz	sampleA
batch1/sampleA_run2_1.fastq.gz	batch1/sampleA_run2_2.fastq.gz	sampleA
batch2/sampleA_run3_1.fastq.gz	batch2/sampleA_run3_2.fastq.gz	sampleA
batch1/sampleB_run1_1.fastq.gz	batch1/sampleB_run1_2.fastq.gz	sampleB
...
```

FASTQ files must be compressed (decompressible with `zcat`) unless you modify the `STAR` command to handle uncompressed files. Multiple FASTQ files (or paired-end file pairs) can be provided for each sample and the reads will be combined into one BAM file per sample.

If your dataset includes both single-end and paired-end samples, the FASTQ map will have some rows with two paths (plus sample ID) and some with one path (plus sample ID). The endedness of each sample is determined by the number of paths and will be run accordingly. Omit `paired_end` from the config so that it doesn't enforce a single endedness. If a sample has multiple FASTQ files (or paired-end file pairs), they must all have the same endedness.

#### Reference genome and annotations

- Set `phenotyping.ref_genome` to the reference FASTA, e.g. `Homo_sapiens.GRCh38.dna.primary_assembly.fa`.
- Set `phenotyping.ref_anno` to a GTF with gene and exon annotations and chromosome names that match the reference genome. For example, `Homo_sapiens.GRCh38.113.chr.gtf`. Pantry should work with GTFs from Ensembl, Gencode, or RefSeq. Any desired quality filtering should be done beforehand.
- For RNA editing, set `edit_sites_bed` under `phenotyping.modality_groups.RNA_editing` to a BED containing the sites to quantify. Include at least the first six standard columns and use coordinates consistent with the reference genome. Pantry generates site IDs from the coordinates.

#### Reuse existing alignments

Pantry will generate its own BAM files from the FASTQ files using the reference files. The sequences themselves will be removed from the new BAM files, so they will be smaller than typical BAM files. If you are sure your existing BAM files are compatible with the reference files, you can symlink to them in intermediate directory, named as expected by the pipeline (either as the STAR output or the final, shrunken BAM files), and update the timestamps to avoid re-running the alignment step. **Do NOT** put any important external files into the intermediate directory, as they could be deleted or overwritten.

### Select modalities

Set `phenotyping.modality_groups` to the groups you want to run and list the expected output files for each group. The [Geuvadis phenotyping manifest](examples/example_input_phenotyping.yml) shows the settings and output filenames for all eight core modalities. The six groups correspond to rule files under `workflow/phenotyping/steps/`.

- `alt_TSS_polyA.smk` quantifies alternative TSS and polyA site usage using [txrevise](https://github.com/kauralasoo/txrevise) followed by [kallisto](https://pachterlab.github.io/kallisto/).
- `expression.smk` quantifies gene expression and isoform ratio using [kallisto](https://pachterlab.github.io/kallisto/). Isoform-level abundances are summed per gene to get gene expression abundances. The same isoform-level abundances are normalized per gene to get isoform proportions.
- `intron_retention.smk` quantifies retained intron PSI using [MAJIQ](https://majiq.biociphers.org/) with `--all-introns`.
- `RNA_editing.smk` quantifies RNA editing using [`samtools mpileup`](https://www.htslib.org/doc/samtools-mpileup.html) with a pre-defined set of edit sites, plus subsequent processing to get edit ratios.
- `splicing.smk` quantifies intron excision ratios using [RegTools](https://regtools.readthedocs.io/en/latest/) followed by [leafCutter](https://davidaknowles.github.io/leafcutter/).
- `stability.smk` quantifies RNA stability using [Subread featureCounts](http://subread.sourceforge.net/) to count reads from constitutive exons and all introns and using their ratio.

Pantry includes defaults for these tools. You can edit the commands and add new modalities in the rule files.

Set `cross_modality: true` under `phenotyping` to combine the normalized BEDs listed in `modality_groups` for each dataset. If LaDDR is enabled, the combined table also includes latent residual phenotypes. This option defaults to `false`.

### Run phenotyping

After editing the `phenotyping` section of `project.yml`, run the workflow from the analysis directory.

```sh
conda activate pantry
snakemake -s "$PANTRY/workflow/phenotyping.smk" --configfile project.yml --profile slurm
```

For local execution, replace `--profile slurm` with `--cores N`. Intron retention uses the `majiq3` Conda environment and requires `--use-conda` for a local run.

### Phenotype files

Pantry writes unnormalized phenotype tables (RNA phenotypes × samples) to `phenotyping/<dataset>/output/unnorm/` and normalized tables to `phenotyping/<dataset>/output/`.

The [BED](https://genome.ucsc.edu/FAQ/FAQformat.html#format1) files include four annotation columns, `chr`, `start`, `end`, and `phenotype_id`, followed by one column per sample containing the phenotype values. There may be one phenotype per gene (e.g. expression) or multiple (e.g. splicing), but in either case the coordinates indicate the transcription start site of the phenotype's gene. This ensures that the same cis-window variants are tested for all phenotypes of the same gene.

Each phenotype ID has the form `modality~gene_id` or `modality~gene_id__feature`. The modality matches the BED filename stem. Feature fields are separated by single underscores. Reference identifiers retain their original spelling, including any version suffixes. Genomic positions in feature IDs use the source method's coordinate convention.

| Modality | Example phenotype ID |
| --- | --- |
| Expression | `expression~ENSG00000078369` |
| Stability | `stability~ENSG00000078369` |
| Isoform usage | `isoforms~Lrp11__XM_063282919.2` |
| Alternative TSS | `alt_TSS~ENSG00000243485__grp1_ENST00000473358` |
| Alternative polyA | `alt_polyA~ENSG00000238009__grp1_ENST00000466430` |
| Splicing | `splicing~ENSG00000227232__1_17055-17233_minus` |
| Intron retention | `intron_retention~ENSG00000230021__1_629007-630222_minus_t` |
| RNA editing site | `RNA_editing~ENSG00000225972__1_629087` |
| RNA editing cluster | `RNA_editing~ENSG00000225972__cluster_1` |
| Latent residual | `latent_residual~ENSG00000008128__PC1` |

The alternative-end IDs retain the txrevise quantification group because relative usage is computed separately within each group. Retained-intron IDs include the MAJIQ event type (`s` or `t`) because the same interval can belong to both. For clustered RNA editing, `RNA_editing.site_to_phenotype.tsv` records the sites in each dataset-specific cluster.

```
#chr	start	end	phenotype_id	HG00315	HG00106	NA18489
1	29569	29570	splicing~ENSG00000227232__1_17055-17233_minus	0.671533	0.654321	0.673716
1	29569	29570	splicing~ENSG00000227232__1_17055-17606_minus	0.0340633	0.037037	0.0241692
```

For modalities with multiple phenotypes per gene, the headerless phenotype-group file pairs the full phenotype ID with its reference gene ID for TensorQTL grouped testing.

```
splicing~ENSG00000227232__1_17055-17233_minus	ENSG00000227232
splicing~ENSG00000227232__1_17055-17606_minus	ENSG00000227232
```

### Optional LaDDR latent residual phenotypes

Download LaDDR and run `pip install -e /path/to/LaDDR` in the `pantry` environment. [LaDDR repository](https://github.com/PejLab/LaDDR) · [LaDDR preprint](https://www.biorxiv.org/content/10.64898/2026.02.20.707100v1)

Set `phenotyping.laddr.enabled: true` to enable latent residual phenotypes. The [Geuvadis phenotyping manifest](examples/example_input_phenotyping.yml) includes a LaDDR configuration.

- `regress_modalities` lists the normalized Pantry modalities to regress out during `laddr coverage`.
- `use_existing_bins` links existing `info/` and `gene_bins/` when set to `true`. The default runs `laddr setup` and `laddr binning`.

The LaDDR rules in `workflow/phenotyping/steps/laddr.smk` run after normalization and store intermediate files in `phenotyping/<dataset>/intermediate/laddr/`.

- Convert Pantry BAM files to bigWig coverage with `bamCoverage`.
- Run `laddr setup` and `laddr binning` or link existing bins, then run `laddr coverage`, `laddr fit`, and `laddr transform`.
- Convert LaDDR output to BED and apply Pantry normalization.

LaDDR adds these files under `phenotyping/<dataset>/`.

- `output/unnorm/latent_residual.bed`
- `output/latent_residual.bed.gz`
- `output/latent_residual.bed.gz.tbi`
- `output/latent_residual.phenotype_groups.txt`

## Pheast

![Pheast pipeline diagram](workflow/pheast/diagram_steps.png)

### Configure Pheast inputs and analyses

Pheast reads normalized BEDs from `phenotyping/<dataset>/output/` by default. To use prepared BEDs, set `pheast.phenotype_dir` to the directory containing them. Each BED and its covariates must contain exactly the samples in the Pheast sample list.

Set `pheast.geno_prefix` to the default PLINK 1 genotype prefix for the `.bed`, `.bim`, and `.fam` files. A dataset can override it with `datasets.<dataset>.pheast.geno_prefix`. You can omit the default if every dataset supplies a prefix. List PLINK individual IDs (IIDs) in the sample file and BED columns. The dataset's panel can contain additional individuals, and every IID within that panel must be unique. Pheast looks up the corresponding family IDs (FIDs) in the panel's `.fam`.

By default, every phenotype chromosome must appear in the genotype `.bim` with the same label, including any `chr` prefix. To analyze only phenotypes on selected chromosomes, set `pheast.chromosomes` to a list of quoted labels, for example `["chr1", "chr2"]`. Each selected label must exist in the genotype panel, and each modality must retain at least one phenotype. The selection applies to the phenotype rows used by QTL mapping, heritability, TWAS training, and phenotype covariate calculation. Trans-QTL mapping still tests variants across the genotype panel.

List the phenotype modalities under `pheast.modalities` and set `grouped: true` for those with a corresponding `<modality>.phenotype_groups.txt` file. Under `pheast.analyses`, list the analyses and expected output filenames. The [Geuvadis Pheast manifest](examples/example_input_pheast.yml) shows the options for QTL mapping, heritability estimation, and TWAS weight training.

Prepared BEDs must use Pantry v2 phenotype IDs in the `modality~gene_id[__feature]` format, with a prefix matching the modality name. Combined-modality BEDs retain each phenotype's source modality prefix.

#### Match phenotype and genotype IDs

If RNA-seq sample IDs differ from genotype IDs, use `prepare_phenotypes.py` to align the BED headers. List the inputs with `--modalities`. With `--map`, the script keeps samples in the tab-delimited, headerless sample-to-individual map, replaces their IDs, and raises an error if multiple samples map to the same individual. With `--individuals`, it keeps only the listed individuals. Both sample filters are optional.

```sh
python "$PANTRY/workflow/pheast/scripts/prepare_phenotypes.py" \
    --indir phenotyping/Liver/output/ \
    --outdir input/phenotypes/ \
    --modalities expression splicing \
    --map input/sample_map.txt \
    --individuals input/individuals.txt
```

Run this from the analysis directory before launching Pheast. Set `pheast.phenotype_dir` to `input/phenotypes/` and `pheast.samples_file` to a list of the individual IDs in the prepared BEDs. The Geuvadis Pheast example archive already contains prepared inputs.

#### Combined-modality cis-QTL mapping

To find conditionally independent cis-QTLs per gene across several modalities, set `phenotyping.cross_modality: true` and run phenotyping. The workflow writes `cross_modality.bed.gz`, `cross_modality.bed.gz.tbi`, and `cross_modality.phenotype_groups.txt` under each dataset's `phenotyping/<dataset>/output/` directory. It preserves the original phenotype IDs and groups them by reference gene.

For a custom subset, leave the option disabled and pass the modality names and the dataset's output directory to the script.

```sh
bash "$PANTRY/workflow/phenotyping/scripts/combine_modalities.sh" \
    --output-dir phenotyping/Liver/output expression splicing
```

Add `cross_modality: {grouped: true}` under `pheast.modalities` and include `"{modality}.cis_independent_qtl.txt.gz"` under `qtl.files`. Pheast includes the combined table in cis-QTL mapping by default and runs TWAS, heritability, and trans-QTL mapping for the individual modalities. To run another configured analysis on the combined table, pass its output path explicitly to Snakemake.

### Run Pheast

Run Pheast after phenotyping finishes or after placing prepared BEDs in the configured input directory. Pheast reads the BEDs when loading the workflow, including during a dry run.

```sh
conda activate pheast
snakemake -s "$PANTRY/workflow/pheast.smk" --configfile project.yml --profile slurm
```

For local execution, replace `--profile slurm` with `--cores N`.

### Pheast output files

Pheast writes results to `pheast/<dataset>/output/<analysis>/`, including cis-QTL files from tensorQTL and TWAS models in the FUSION compressed archive format. [FUSION model archives](http://gusevlab.org/projects/fusion/#download-pre-computed-predictive-models)

The informational QTL report `qtl/genotype_qc.tsv` summarizes the dataset's genotype panel using only the dataset's samples. `maf_threshold` is the cutoff passed to tensorQTL, either the fixed `qtl_maf_threshold` or `qtl_min_allele_count / (2 * n_samples)`. `variants_below_maf_threshold` and `fraction_below_maf_threshold` summarize that cutoff across panel variants with at least one call in the cohort, before any cis-window or other mapping filters. `variants_below_min_allele_count` reports a separate count based on observed genotypes. Variants with no calls are counted in `variants_with_no_calls` and excluded from the MAF and minor allele count summaries.

TWAS batch workers limit OpenBLAS, OpenMP, MKL, BLIS, and Accelerate to one thread per subprocess. `twas_threads` controls how many phenotypes are fitted concurrently. Each phenotype's wall time, including input preparation and cleanup but excluding time queued for a worker, is recorded in `elapsed_seconds` in the batch status table. A sibling `<batch_start>_<batch_end>.timings.tsv` table is updated atomically after every completed phenotype, including scientific skips and failures, so completed timings remain available when a batch fails or is interrupted. An interrupted phenotype has no completed timing.

## Run multiple datasets

See the [multi-dataset manifest](examples/multi_dataset.yml) for an example with two tissues. List each dataset under `datasets` with its `samples_file`. Sample IDs must be unique within each dataset and may repeat across datasets. Configure modalities and analyses once in the top-level stage sections. Under `datasets.<dataset>.phenotyping`, you can override `samples_file`, `fastq_map`, `fastq_dir`, `read_length`, or `paired_end`. Under `datasets.<dataset>.pheast`, you can override `samples_file`, `phenotype_dir`, `chromosomes`, or `geno_prefix`.

Phenotyping datasets in a project share a genome FASTA and GTF. Generated reference files go in `phenotyping/reference/` unless you set `intermediate_ref_dir`. Each distinct read length uses a separate STAR index.

Each optional `splicing_groups` entry lists datasets whose junction counts contribute to one LeafCutter discovery run. The group writes a refined cluster file and cluster-to-gene table under `phenotyping/splicing_groups/<group>/`. Each member quantifies its own samples against those clusters and applies its own mean-usage filter and normalization. A phenotype can therefore be present in just one tissue. Adding a member can change cluster membership and numbering for the entire group. Datasets outside the groups use independent splicing discovery.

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

## Contributing modalities

**Contact us** if you have a method for an additional modality that you would like to add to Pantry. Your collaboration will result in authorship on a subsequent Pantry publication, and Pantry users will be instructed to cite your original study every time they use the results in a publication.
