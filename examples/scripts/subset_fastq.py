"""Generate FASTQ files and a sample map for the Geuvadis phenotyping example.

Use the source BAMs to identify reads in the first 2 Mb of chromosome 1.
"""

import argparse
import gzip
from pathlib import Path
from subprocess import PIPE, CalledProcessError, Popen


def subset_fastq(fastq: Path, read_ids: set[str], output: Path):
    """Write the FASTQ records matching the selected read IDs."""
    output.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(fastq, 'rt') as source, gzip.open(output, 'wt') as target:
        for header in source:
            record = [header, next(source), next(source), next(source)]
            if header.split()[0][1:] in read_ids:
                target.writelines(record)


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('fastq_dir', type=Path)
parser.add_argument('fastq_map', type=Path)
parser.add_argument('bam_dir', type=Path)
args = parser.parse_args()

samples = set(Path('input/samples.txt').read_text().splitlines())
seen = set()
with args.fastq_map.open() as source, Path('input/fastq_map.txt').open('w') as out:
    for line in source:
        fastq1, fastq2, sample = line.rstrip('\n').split('\t')
        if sample not in samples:
            continue
        seen.add(sample)
        print(sample, flush=True)
        bam = args.bam_dir / f'{sample}.bam'
        command = ['samtools', 'view', bam, '1:1-2000000']
        with Popen(command, stdout=PIPE, text=True) as alignments:
            read_ids = {record.split('\t', 1)[0] for record in alignments.stdout}
            if status := alignments.wait():
                raise CalledProcessError(status, command)
        output_paths = []
        for fastq in map(Path, (fastq1, fastq2)):
            output = fastq.with_name(f'chr1_0-2Mb.{fastq.name}')
            subset_fastq(args.fastq_dir / fastq, read_ids, Path('input/fastq') / output)
            output_paths.append(str(output))
        out.write('\t'.join([*output_paths, sample]) + '\n')

if seen != samples:
    raise ValueError(f'Samples missing from the FASTQ map: {sorted(samples - seen)}')
