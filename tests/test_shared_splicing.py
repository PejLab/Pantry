"""Exercise joint discovery, gene mapping and dataset-specific usage filtering."""

from pathlib import Path
import subprocess

import pandas as pd
import yaml


SNAKEFILE = Path(__file__).resolve().parents[1] / 'workflow/phenotyping.smk'


def test_shared_clusters(tmp_path):
    # The third intron's distal boundary is the only evidence for gene B.
    gtf = []
    for gene, start, end in [('A', 10, 100), ('B', 401, 500)]:
        for feature in ['gene', 'transcript', 'exon']:
            gtf.append(f'1\ttest\t{feature}\t{start}\t{end}\t.\t+\t.\t'
                       f'gene_id "{gene}"; transcript_id "{gene}.1";\n')
    (tmp_path / 'ref.gtf').write_text(''.join(gtf))
    (tmp_path / 'ref.fa').write_text('>1\n' + 'A' * 500 + '\n')

    datasets = {}
    for tissue, counts, read_length in [('heart', [60, 40, 50], 75), ('liver', [40, 60, 0], 100)]:
        samples = ['same_rat', tissue + '_rat']
        (tmp_path / f'{tissue}.txt').write_text('\n'.join(samples) + '\n')
        (tmp_path / f'{tissue}.map').write_text(''.join(f'{s}.1.fq\t{s}.2.fq\t{s}\n' for s in samples))
        datasets[tissue] = {'samples_file': f'{tissue}.txt',
                            'phenotyping': {'fastq_map': f'{tissue}.map', 'read_length': read_length}}
        directory = tmp_path / 'phenotyping' / tissue / 'intermediate/splicing'
        directory.mkdir(parents=True)
        for sample in samples:
            lines = [f'1\t90\t{end + 9}\tj\t{count}\t+\t90\t{end + 9}\t0\t2\t10,10\t0,{end - 91}\n'
                     for end, count in zip([201, 301, 401], counts) if count]
            (directory / f'{sample}.junc').write_text(''.join(lines))

    config = {'datasets': datasets, 'splicing_groups': {'both': list(datasets)},
              'phenotyping': {'fastq_dir': '.', 'read_length': 75, 'ref_genome': 'ref.fa',
                              'ref_anno': 'ref.gtf', 'modality_groups': {
                                  'splicing': {'files': ['unnorm/splicing.bed']}}}}
    (tmp_path / 'project.yml').write_text(yaml.safe_dump(config))
    command = ['snakemake', '-s', str(SNAKEFILE), '--configfile', 'project.yml', '--cores', '1']
    subprocess.run(command + ['-n'], cwd=tmp_path, check=True)
    subprocess.run(command, cwd=tmp_path, check=True)

    for tissue, expected in [('heart', {201: 0.4, 301: 40/150, 401: 50/150}),
                             ('liver', {201: 0.4, 301: 0.6})]:
        bed = pd.read_csv(tmp_path / 'phenotyping' / tissue / 'output/unnorm/splicing.bed', sep='\t')
        assert list(bed.columns[4:]) == ['same_rat', tissue + '_rat']
        values = bed.set_index('phenotype_id')['same_rat']
        expected_ids = {f'splicing~{gene}__1_100-{end}_plus': usage
                        for gene in ['A', 'B'] for end, usage in expected.items()}
        pd.testing.assert_series_equal(values.sort_index(), pd.Series(expected_ids).sort_index(),
                                       check_names=False, atol=1e-6)

    for mate in (1, 2):
        (tmp_path / f'same_rat.{mate}.fq').touch()
    for tissue, read_length in [('heart', 75), ('liver', 100)]:
        target = f'phenotyping/{tissue}/intermediate/star_out/same_rat.Aligned.sortedByCoord.out.bam'
        result = subprocess.run(command + ['-np', target], cwd=tmp_path, check=True,
                                capture_output=True, text=True)
        plan = result.stdout + result.stderr
        assert f'--genomeDir phenotyping/reference/star_index_{read_length}' in plan
        assert f'--sjdbOverhang {read_length - 1}' in plan
