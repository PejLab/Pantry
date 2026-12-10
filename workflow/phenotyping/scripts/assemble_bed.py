"""Assemble data into an RNA phenotype BED file"""

import argparse
from pathlib import Path
from gtfparse import read_gtf
import numpy as np
import pandas as pd

def write_bed(df: pd.DataFrame, sample_ids: list, bed: Path):
    ids = df['phenotype_id']
    payload = ids.str.extract(r'^[^~]+~([^~]+)$', expand=False)
    genes = payload.str.split('__', n=1).str[0]
    if genes.isna().any() or not genes.eq(df['gene_id']).all():
        raise ValueError(f'Invalid phenotype ID or ambiguous gene ID for {bed}')
    duplicates = ids[ids.duplicated()].unique()
    if len(duplicates):
        raise ValueError(f'Duplicate phenotype IDs for {bed}: {duplicates[:5].tolist()}')
    df[['#chr', 'start', 'end', 'phenotype_id'] + sample_ids].to_csv(
        bed, sep='\t', index=False, float_format='%g'
    )


def interval_feature(chrom: pd.Series, start: pd.Series, end: pd.Series, strand: pd.Series) -> pd.Series:
    return chrom + '_' + start + '-' + end + '_' + strand.replace({'+': 'plus', '-': 'minus'})


def load_tss(ref_anno: Path) -> pd.DataFrame:
    """Load TSS annotations from GTF file
    
    Returns TSS as the first four columns of the BED format, meaning the
    coordinates are 0-based and chromEnd is just chromStart + 1.
    """
    anno = read_gtf(ref_anno)
    # Newer versions return a polars DF by default, but not all versions allow
    # return type to be specified, so this handles older and newer versions:
    if type(anno).__module__ == 'polars.dataframe.frame':
        anno = anno.to_pandas()
    anno = anno.loc[anno['feature'] == 'gene', :]
    anno['chromEnd'] = np.where(anno['strand'] == '+', anno['start'], anno['end'])
    anno['chromStart'] = anno['chromEnd'] - 1  # BED coordinates are 0-based
    anno['#chrom'] = anno['seqname']
    anno = anno.sort_values(['#chrom', 'chromStart'])
    anno = anno[['#chrom', 'chromStart', 'chromEnd', 'gene_id']]
    # Rename columns for tensorQTL:
    anno.columns = ['#chr', 'start', 'end', 'gene_id']
    return anno

def load_tss_with_gene_id_base(ref_anno: Path) -> pd.DataFrame:
    """Load TSS annotations with versionless gene IDs for external tools."""
    anno = load_tss(ref_anno)
    anno['gene_id_base'] = anno['gene_id'].astype(str).str.split('.').str[0]
    return anno

def load_exons(ref_anno: Path) -> pd.DataFrame:
    """Load exon annotations
    
    Returns exons with start and end oriented on the gene's strand.
    """
    anno = read_gtf(ref_anno)
    if type(anno).__module__ == 'polars.dataframe.frame':
        anno = anno.to_pandas()
    anno = anno.loc[anno['feature'] == 'exon', :]
    anno['chrom'] = anno['seqname']
    anno['exonStart'] = np.where(anno['strand'] == '+', anno['start'], anno['end'])
    anno['exonEnd'] = np.where(anno['strand'] == '+', anno['end'], anno['start'])
    return anno[['gene_id', 'chrom', 'exonStart', 'exonEnd']]

def transcript_to_gene_map(ref_anno: Path) -> pd.DataFrame:
    """Load transcript IDs and corresponding gene IDs from GTF file"""
    anno = read_gtf(ref_anno)
    if type(anno).__module__ == 'polars.dataframe.frame':
        anno = anno.to_pandas()
    anno = anno.loc[anno['feature'] == 'transcript', :]
    return anno[['gene_id', 'transcript_id']]

def map_introns_to_genes(introns: list, exons: pd.DataFrame) -> pd.DataFrame:
    """Map de novo splice junctions to genes based on known exon boundaries"""
    exons['exonStart'] = exons['exonStart'].astype(str)
    exons['exonEnd'] = exons['exonEnd'].astype(str)
    df = pd.DataFrame({'intron': introns})
    # Expected intron format: chrom:start:end:clu_<cluster>_<strand>
    # Some chromosome IDs contain underscores (e.g. "NC_000001.11"), so split
    # first by colon and then split the last field by underscores.
    df[['chrom', 'chr_start', 'chr_end', 'cluster_info']] = df['intron'].str.split(':', expand=True)
    df[['clu', 'cluster', 'strand']] = df['cluster_info'].str.split('_', expand=True)
    df['start'] = np.where(df['strand'] == '+', df['chr_start'], df['chr_end'])
    df['end'] = np.where(df['strand'] == '+', df['chr_end'], df['chr_start'])
    start_matches = df.merge(
        exons[['chrom', 'exonEnd', 'gene_id']].rename(columns={'exonEnd': 'start'}),
        on=['chrom', 'start'],
        how='inner'
    )
    end_matches = df.merge(
        exons[['chrom', 'exonStart', 'gene_id']].rename(columns={'exonStart': 'end'}),
        on=['chrom', 'end'],
        how='inner'
    )
    df = pd.concat([start_matches, end_matches])
    clust_genes = df.groupby('cluster', group_keys=False).agg({'gene_id': pd.Series.unique})
    clust_genes = clust_genes.reset_index().explode('gene_id')
    return clust_genes

def load_kallisto(sample_ids: list, kallisto_dir: Path, units: str) -> pd.DataFrame:
    """Assemble kallisto est_counts or tpm outputs into a table"""
    counts = []
    for i, sample in enumerate(sample_ids):
        fname = kallisto_dir / sample / 'abundance.tsv'
        d = pd.read_csv(fname, sep='\t', index_col='target_id')
        d = d[units] # est_counts or tpm
        d.name = sample
        # Store in lists and concat all at once to avoid 'PerformanceWarning: DataFrame is highly fragmented' warning
        counts.append(d)
    return pd.concat(counts, axis=1)

def assemble_alt_TSS_polyA(sample_ids: list, group1_dir: Path, group2_dir: Path, units: str, ref_anno: Path, bed: Path, min_frac: float = 0.05, max_frac: float = 0.95, *, modality: str):
    """Assemble txrevise-based kallisto outputs into BED file
    
    By default, txrevise produces two sets of annotations per annotation type.
    Relative TSS/polyA site usage should be calculated within each set, and
    can then be combined to produce a single BED file.
    """
    df1 = load_kallisto(sample_ids, group1_dir, units)
    df2 = load_kallisto(sample_ids, group2_dir, units)

    # This assumes target_id is e.g. {gene_id}.grp_1.downstream.{transcript_id}
    df1['gene_id'] = df1.index.str.split('.grp_', n=1, regex=False).str[0]
    df2['gene_id'] = df2.index.str.split('.grp_', n=1, regex=False).str[0]

    # Calculate proportion of each transcript in each gene_id:
    gene_ids = df1['gene_id'] # groupby/apply removes gene_id, so save it to add back
    df1 = df1.groupby('gene_id', group_keys=False).apply(lambda x: x / x.sum(axis=0))
    # Remove sites with mean relative usage < `min_frac` or > `max_frac`:
    df1 = df1[(df1.mean(axis=1) >= min_frac) & (df1.mean(axis=1) <= max_frac)]
    df1 = df1.join(gene_ids, how='left')

    gene_ids = df2['gene_id']
    df2 = df2.groupby('gene_id', group_keys=False).apply(lambda x: x / x.sum(axis=0))
    # Remove sites with mean relative usage < `min_frac` or > `max_frac`:
    df2 = df2[(df2.mean(axis=1) >= min_frac) & (df2.mean(axis=1) <= max_frac)]
    df2 = df2.join(gene_ids, how='left')

    df = pd.concat([df1, df2], axis=0)
    position = {'alt_TSS': 'upstream', 'alt_polyA': 'downstream'}[modality]
    features = df.index.str.extract(rf'\.grp_([12])\.{position}\.(.+)$')
    if features.isna().any().any():
        raise ValueError(f'Unexpected txrevise target IDs for {modality}')
    df['phenotype_id'] = (
        modality + '~' + df['gene_id'] + '__grp' + features[0].to_numpy()
        + '_' + features[1].to_numpy()
    )

    # Use gene's TSS for all of its isoforms:
    anno = load_tss(ref_anno)
    df = anno.merge(df, on='gene_id', how='inner')
    write_bed(df, sample_ids, bed)

def assemble_expression(sample_ids: list, kallisto_dir: Path, units: str, ref_anno: Path, bed_iso: Path, bed_gene: Path, min_count: int = 10, min_frac: float = 0.05, max_frac: float = 0.95, log2_expr: bool = False):
    """Assemble kallisto est_counts or tpm outputs into isoform- and gene-level BED files
    
    Isoform values are normalized to relative abundance in each gene. Isoforms
    with fewer than `min_count` reads on average are excluded
    (`est_counts` read counts are always used for this filtering).
    """
    df_iso = load_kallisto(sample_ids, kallisto_dir, units)

    # Record isoforms with any value >= `min_count` to keep:
    if units == 'est_counts':
        df_counts = df_iso
    else:
        df_counts = load_kallisto(sample_ids, kallisto_dir, 'est_counts')
    iso_enough_counts = df_counts[df_counts.mean(axis=1) >= min_count].index

    df_iso.index = df_iso.index.rename('transcript_id')
    gene_map = transcript_to_gene_map(ref_anno).set_index('transcript_id')
    df_iso = df_iso.join(gene_map, how='inner')
    assert df_iso.shape[0] > 0, 'No matching isoforms in kallisto output and reference annotation'

    # Also get gene-level expression:
    df_gene = df_iso.reset_index().drop('transcript_id', axis=1).groupby('gene_id', group_keys=True).sum()
    if log2_expr:
        df_gene = np.log2(df_gene + 1)

    # Calculate proportion of each transcript in each gene_id:
    df_iso = df_iso.groupby('gene_id', group_keys=False).apply(lambda x: x / x.sum(axis=0))
    # Remove isoforms with mean read count < `min_count`:
    df_iso = df_iso[df_iso.index.isin(iso_enough_counts)]
    # Remove isoforms with mean relative abundance < `min_frac` or > `max_frac`:
    df_iso = df_iso[(df_iso.mean(axis=1) >= min_frac) & (df_iso.mean(axis=1) <= max_frac)]
    # groupby/apply removes gene_id, so add them back
    df_iso = df_iso.join(gene_map, how='left')

    anno = load_tss(ref_anno)
    df_iso = anno.merge(df_iso.reset_index(), on='gene_id', how='inner')
    df_iso['phenotype_id'] = 'isoforms~' + df_iso['gene_id'] + '__' + df_iso['transcript_id']
    write_bed(df_iso, sample_ids, bed_iso)

    df_gene = anno.merge(df_gene.reset_index(), on='gene_id', how='inner')
    df_gene['phenotype_id'] = 'expression~' + df_gene['gene_id']
    write_bed(df_gene, sample_ids, bed_gene)

def assemble_latent(data: Path, ref_anno: Path, bed: Path):
    """Convert latent RNA phenotyping output into BED file"""
    df = pd.read_csv(data, sep='\t')
    sample_ids = list(df.columns[2:])
    anno = load_tss(ref_anno)
    df = anno.merge(df, on='gene_id', how='inner')
    df['phenotype_id'] = 'latent_residual~' + df['gene_id'] + '__' + df['PC']
    write_bed(df, sample_ids, bed)

def assemble_RNA_editing(data: Path, ref_anno: Path, bed: Path):
    """Convert prepared RNA editing phenotype matrix into BED file."""
    df = pd.read_csv(data, sep='\t')
    sample_ids = list(df.columns[1:])
    df = df.rename(columns={df.columns[0]: 'phenotype_id'})
    df['gene_id'] = df['phenotype_id'].str.extract(r'^RNA_editing~([^~]+?)__[^~]+$', expand=False)
    if df['gene_id'].isna().any():
        raise ValueError('Expected RNA_editing~gene__feature IDs from prepare_rna_editing_phenotypes.py')

    anno = load_tss(ref_anno)
    df = anno.merge(df, on='gene_id', how='inner')
    write_bed(df, sample_ids, bed)

def annotate_splicing_clusters(clusters: Path, ref_anno: Path, output: Path):
    introns = []
    with clusters.open() as handle:
        for number, line in enumerate(handle, start=1):
            locus, *junctions = line.split()
            chrom, strand = locus.rsplit(':', 1)
            for junction in junctions:
                start, end, _ = junction.split(':')
                introns.append(f'{chrom}:{start}:{end}:clu_{number}_{strand}')
    genes = map_introns_to_genes(introns, load_exons(ref_anno))
    genes.to_csv(output, sep='\t', index=False)


def assemble_splicing(counts: Path, ref_anno: Path, bed: Path, min_frac: float = 0.05, max_frac: float = 0.95, cluster_genes: Path = None):
    """Convert leafcutter output into splicing BED file"""
    df = pd.read_csv(counts, sep=' ')
    sample_ids = list(df.columns)
    cluster = df.index.str.extract(r'clu_(\d+)_', expand=False)
    df = df.groupby(cluster, group_keys=False).apply(lambda g: g / g.sum(axis=0))
    # Remove junctions with mean relative usage < `min_frac` or > `max_frac`:
    df = df[(df.mean(axis=1) >= min_frac) & (df.mean(axis=1) <= max_frac)]
    df['cluster'] = df.index.str.extract(r'clu_(\d+)_', expand=False)
    df.index = df.index.rename('intron')
    df = df.reset_index()

    if cluster_genes is None:
        genes = map_introns_to_genes(df['intron'], load_exons(ref_anno))
    else:
        genes = pd.read_csv(cluster_genes, sep='\t', dtype=str)
    df = df.merge(genes, on='cluster', how='left')

    anno = load_tss(ref_anno)
    df = anno.merge(df, on='gene_id', how='inner')
    parts = df['intron'].str.extract(r'^([^:]+):(\d+):(\d+):clu_\d+_(.+)$')
    feature = interval_feature(parts[0], parts[1], parts[2], parts[3])
    df['phenotype_id'] = 'splicing~' + df['gene_id'] + '__' + feature
    write_bed(df, sample_ids, bed)

def assemble_intron_retention(data: Path, ref_anno: Path, bed: Path):
    """Convert retained-intron PSI values from MAJIQ into BED format."""
    df = pd.read_csv(data, sep='\t', dtype={'seqid': str})
    metadata_cols = {
        'majiq_ir_id',
        'ec_idx',
        'seqid',
        'start',
        'end',
        'strand',
        'gene_id',
        'gene_id_base',
        'gene_name',
        'event_type',
        'is_denovo',
        'event_denovo',
        'ref_exon_start',
        'ref_exon_end',
        'other_exon_start',
        'other_exon_end',
    }
    sample_ids = [col for col in df.columns if col not in metadata_cols]

    if 'gene_id_base' not in df.columns:
        df['gene_id_base'] = df['gene_id'].astype(str).str.split('.').str[0]
    df['feature'] = interval_feature(
        df['seqid'], df['start'].astype(int).astype(str), df['end'].astype(int).astype(str), df['strand']
    ) + '_' + df['event_type']
    anno = load_tss_with_gene_id_base(ref_anno)
    df = anno.merge(df[['gene_id_base', 'feature'] + sample_ids], on='gene_id_base', how='inner')
    df['phenotype_id'] = 'intron_retention~' + df['gene_id'] + '__' + df['feature']
    write_bed(df, sample_ids, bed)

def load_featureCounts(sample_ids: list, counts_dir: Path, feature: str, min_count: int = 10) -> pd.DataFrame:
    """Assemble featureCounts outputs into a table"""
    counts = []
    for i, sample in enumerate(sample_ids):
        fname_ex = counts_dir / f'{sample}.{feature}.counts.txt'
        d = pd.read_csv(fname_ex, sep='\t', index_col='Geneid', skiprows=1)
        d = d.iloc[:, 5]
        d.name = sample
        d[d < min_count] = np.nan
        # Store in lists and concat all at once to avoid 'PerformanceWarning: DataFrame is highly fragmented' warning
        counts.append(d)
    return pd.concat(counts, axis=1)

def assemble_stability(sample_ids: list, stab_dir: Path, ref_anno: Path, bed: Path):
    """Assemble exon to intron read ratios into mRNA stability BED file"""
    exon = load_featureCounts(sample_ids, stab_dir, 'exonic')
    intron = load_featureCounts(sample_ids, stab_dir, 'intronic')
    genes = exon.index[np.isin(exon.index, intron.index)]
    assert exon.loc[genes, :].index.equals(intron.loc[genes, :].index)
    assert exon.columns.equals(intron.columns)
    df = exon.loc[genes, :] / intron.loc[genes, :]
    df = df[df.isnull().mean(axis=1) <= 0.5]

    anno = load_tss(ref_anno)
    df.index = df.index.rename('gene_id')
    df = anno.merge(df.reset_index(), on='gene_id', how='inner')
    df['phenotype_id'] = 'stability~' + df['gene_id']
    write_bed(df, sample_ids, bed)

def _load_samples(path: Path) -> list[str]:
    return pd.read_csv(path, sep='\t', header=None, dtype=str)[0].tolist()

def main():
    parser = argparse.ArgumentParser(description='Assemble data into an RNA phenotype BED file')
    sub = parser.add_subparsers(dest='cmd', required=True)

    # alt_TSS_polyA
    p_tss = sub.add_parser('alt-tss-polya', help='Assemble txrevise alt TSS or polyA usage')
    p_tss.add_argument('--modality', choices=['alt_TSS', 'alt_polyA'], required=True)
    p_tss.add_argument('--samples', type=Path, required=True, help='Path to sample IDs file (one sample ID per line)')
    p_tss.add_argument('--group1-dir', type=Path, required=True, help='Group 1 directory (path of grp_1.upstream for TSS, grp_1.downstream for polyA) containing kallisto output directories named by sample')
    p_tss.add_argument('--group2-dir', type=Path, required=True, help='Group 2 directory (path of grp_2.upstream for TSS, grp_2.downstream for polyA) containing kallisto output directories named by sample')
    p_tss.add_argument('--ref-anno', dest='ref_anno', type=Path, required=True, help='Reference annotation GTF file')
    p_tss.add_argument('--output', type=Path, required=True, help='Output BED file')
    p_tss.add_argument('--min-frac', type=float, default=0.05, help='Minimum mean fraction for TSS/polyA site to be included')
    p_tss.add_argument('--max-frac', type=float, default=0.95, help='Maximum mean fraction for TSS/polyA site to be included')

    # expression
    p_expr = sub.add_parser('expression', help='Assemble isoform- and gene-level expression')
    p_expr.add_argument('--samples', type=Path, required=True, help='Path to sample IDs file (one sample ID per line)')
    p_expr.add_argument('--input-dir', type=Path, required=True, help='Directory containing kallisto output directories named by sample')
    p_expr.add_argument('--ref-anno', dest='ref_anno', type=Path, required=True, help='Reference annotation GTF file')
    p_expr.add_argument('--output-isoforms', type=Path, required=True, help='Isoform ratio BED')
    p_expr.add_argument('--output-expression', type=Path, required=True, help='Gene-level expression BED')
    p_expr.add_argument('--min-count', type=int, default=10, help='Minimum mean count for isoform to be included in isoform-level BED')
    p_expr.add_argument('--min-frac', type=float, default=0.05, help='Minimum mean relative abundance for isoform to be included in isoform-level BED')
    p_expr.add_argument('--max-frac', type=float, default=0.95, help='Maximum mean relative abundance for isoform to be included in isoform-level BED')
    p_expr.add_argument('--units', choices=['tpm', 'est_counts'], default='tpm',
                        help='Units to read from kallisto abundance.tsv (tpm or est_counts). Defaults to tpm')
    p_expr.add_argument('--log2-expr', action='store_true',
                        help='If set, gene-level expression values are log2 transformed (log2(x + 1)) before being written to BED file')

    # latent
    p_lat = sub.add_parser('latent', help='Assemble latent RNA PCs')
    p_lat.add_argument('--input', type=Path, required=True, help='Phenotype table produced by LaDDR')
    p_lat.add_argument('--ref-anno', dest='ref_anno', type=Path, required=True, help='Reference annotation GTF file')
    p_lat.add_argument('--output', type=Path, required=True, help='Output BED file')

    # RNA editing
    p_edit = sub.add_parser('rna-editing', help='Assemble RNA editing phenotypes')
    p_edit.add_argument('--input', type=Path, required=True, help='Prepared RNA editing phenotype matrix')
    p_edit.add_argument('--ref-anno', dest='ref_anno', type=Path, required=True, help='Reference annotation GTF file')
    p_edit.add_argument('--output', type=Path, required=True, help='Output BED file')

    # splicing
    p_genes = sub.add_parser('splicing-cluster-genes', help='Map shared LeafCutter clusters to genes')
    p_genes.add_argument('--clusters', type=Path, required=True)
    p_genes.add_argument('--ref-anno', type=Path, required=True)
    p_genes.add_argument('--output', type=Path, required=True)
    p_sp = sub.add_parser('splicing', help='Assemble leafcutter splicing phenotypes')
    p_sp.add_argument('--input', type=Path, required=True, help='leafcutter per-junction counts')
    p_sp.add_argument('--ref-anno', dest='ref_anno', type=Path, required=True, help='Reference annotation GTF file')
    p_sp.add_argument('--output', type=Path, required=True, help='Output BED file')
    p_sp.add_argument('--cluster-genes', type=Path, help='Gene mappings from the shared refined clusters')
    p_sp.add_argument('--min-frac', type=float, default=0.05, help='Minimum mean fraction for junction to be included')
    p_sp.add_argument('--max-frac', type=float, default=0.95, help='Maximum mean fraction for junction to be included')

    # intron retention
    p_ir = sub.add_parser('intron-retention', help='Assemble MAJIQ retained-intron PSI phenotypes')
    p_ir.add_argument('--input', type=Path, required=True, help='Retained-intron PSI table from extract_ir_psi.py')
    p_ir.add_argument('--ref-anno', dest='ref_anno', type=Path, required=True, help='Reference annotation GTF file')
    p_ir.add_argument('--output', type=Path, required=True, help='Output BED file')

    # stability
    p_stab = sub.add_parser('stability', help='Assemble mRNA stability (exon/intron ratios)')
    p_stab.add_argument('--samples', type=Path, required=True, help='Path to sample IDs file (one sample ID per line)')
    p_stab.add_argument('--input-dir', type=Path, required=True, help='Directory containing {sample}.exonic.counts.txt and {sample}.intronic.counts.txt files')
    p_stab.add_argument('--ref-anno', dest='ref_anno', type=Path, required=True, help='Reference annotation GTF file')
    p_stab.add_argument('--output', type=Path, required=True, help='Output BED file')

    args = parser.parse_args()

    if args.cmd == 'alt-tss-polya':
        samples = _load_samples(args.samples)
        assemble_alt_TSS_polyA(samples, args.group1_dir, args.group2_dir, 'tpm',
                               args.ref_anno, args.output,
                               min_frac=args.min_frac, max_frac=args.max_frac, modality=args.modality)
    elif args.cmd == 'expression':
        samples = _load_samples(args.samples)
        assemble_expression(samples, args.input_dir, args.units,
                            args.ref_anno, args.output_isoforms, args.output_expression,
                            min_count=args.min_count,
                            min_frac=args.min_frac, max_frac=args.max_frac,
                            log2_expr=args.log2_expr)
    elif args.cmd == 'intron-retention':
        assemble_intron_retention(args.input, args.ref_anno, args.output)
    elif args.cmd == 'latent':
        assemble_latent(args.input, args.ref_anno, args.output)
    elif args.cmd == 'rna-editing':
        assemble_RNA_editing(args.input, args.ref_anno, args.output)
    elif args.cmd == 'splicing-cluster-genes':
        annotate_splicing_clusters(args.clusters, args.ref_anno, args.output)
    elif args.cmd == 'splicing':
        assemble_splicing(args.input, args.ref_anno, args.output,
                          min_frac=args.min_frac, max_frac=args.max_frac, cluster_genes=args.cluster_genes)
    elif args.cmd == 'stability':
        samples = _load_samples(args.samples)
        assemble_stability(samples, args.input_dir, args.ref_anno, args.output)

if __name__ == '__main__':
    main()
