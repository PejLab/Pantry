from pathlib import Path
from gtfparse import read_gtf
import math
import numpy as np
import pandas as pd

pantry_scripts = Path(workflow.current_basedir) / 'scripts'

# This code validates and processes the configuration and sets global variables:
include: 'steps/setup.smk'

## General functions used by multiple snakefiles

def fastq_inputs(wildcards) -> list:
    """Get the list of FASTQ file paths for a sample.
    
    Returns a list of paths. For paired-end samples, file pairs are adjacent
    in the list, e.g. [runA_1.fq.gz runA_2.fq.gz runB_1.fq.gz runB_2.fq.gz].
    For single-end samples, returns just the list of files.
    """
    paths, is_paired = phenotyping_data[wildcards.dataset]['fastq_map'][wildcards.sample_id]
    if is_paired:
        result = []
        for i in range(len(paths[0])):
            result.append(paths[0][i])
            result.append(paths[1][i])
        return result
    else:
        return paths

def kallisto_single_end_flag(wildcards):
    """Get the kallisto single-end flag for a sample."""
    paths, is_paired = phenotyping_data[wildcards.dataset]['fastq_map'][wildcards.sample_id]
    options = phenotyping_data[wildcards.dataset]
    return '' if is_paired else f"--single --fragment-length {options['fragment_length_mean']} --sd {options['fragment_length_sd']}"

## Load rules from all the snakefiles

include: 'steps/align.smk'
for modality_group in modality_groups:
    include: f'steps/{modality_group}.smk'
if laddr_enabled:
    include: 'steps/laddr.smk'

## Additional general rules

rule index_bam:
    """Index a BAM file."""
    input:
        '{basename}.bam',
    output:
        '{basename}.bam.bai',
    params:
        add_threads = lambda w, threads: threads - 1,
    threads: 8
    shell:
        # It expects the number of *additional* threads to use beyond the first.
        'samtools index -@ {params.add_threads} {input}'

rule index_bed:
    """Index a BED file."""
    localrule: True
    input:
        output_dir / '{pheno}.bed.gz',
    output:
        output_dir / '{pheno}.bed.gz.tbi'
    shell:
        'tabix {input}'

rule phenotype_groups:
    """Group phenotypes by reference gene ID for TensorQTL."""
    localrule: True
    input:
        bed = output_dir / '{pheno}.bed.gz',
        parser = pantry_scripts.parent.parent / 'common' / 'phenotype_ids.py',
    output:
        output_dir / '{pheno}.phenotype_groups.txt'
    shell:
        'zcat {input.bed:q} | python3 {input.parser:q} groups --modality {wildcards.pheno:q} > {output:q}'

if cross_modality_enabled:
    ruleorder: combine_modalities > index_bed
    ruleorder: combine_modalities > phenotype_groups

    rule combine_modalities:
        """Combine normalized phenotype BEDs for cross-modality cis-QTL mapping."""
        input:
            beds = expand(
                str(output_dir / '{modality}.bed.gz'),
                allow_missing=True,
                modality=cross_modality_sources,
            ),
            script = pantry_scripts / 'combine_modalities.sh',
            parser = pantry_scripts.parent.parent / 'common' / 'phenotype_ids.py',
        output:
            output_dir / 'cross_modality.bed.gz',
            output_dir / 'cross_modality.bed.gz.tbi',
            output_dir / 'cross_modality.phenotype_groups.txt',
        params:
            output_dir = str(output_dir),
            modalities = cross_modality_sources,
        shell:
            'bash {input.script:q} --output-dir {params.output_dir:q} {params.modalities:q}'

rule index_fasta:
    """Index a FASTA file, e.g. to get chromosome lengths from reference genome."""
    input:
        '{basename}.fa',
    output:
        '{basename}.fa.fai',
    shell:
        'samtools faidx {input}'

rule extract_cdna:
    """Extract cDNA sequences from a genome and GTF file.
    
    Empty transcript_id fields, which appear in gene entries in some GTFs,
    results in 'Error: no valid ID found for GFF record', so they are removed
    before running gffread.
    """
    localrule: True
    input:
        ref_genome = ref_genome,
        ref_anno = ref_anno,
    output:
        ref_cdna,
    shell:
        """
        sed '/transcript_id "";/d' {input.ref_anno} \
            | gffread -g {input.ref_genome} -w - - \
            | bgzip -c \
            > {output}
        """

if groups:
    include: 'steps/shared_splicing.smk'
