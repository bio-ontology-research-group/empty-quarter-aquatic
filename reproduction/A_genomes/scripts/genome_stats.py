#!/usr/bin/env python3
"""Per-genome assembly statistics from FASTA files (plain or gzip).

Usage: genome_stats.py GENOME_DIR OUT.tsv
Each file <key>.fa(.gz) in GENOME_DIR gives one row: contigs, total length, N50, L50,
largest contig, GC% over A/C/G/T, GC% over all bases (seqkit convention), N count.
"""
import gzip, re, sys
from pathlib import Path


def read_fasta(path):
    op = gzip.open if path.suffix == '.gz' else open
    seqs, cur = [], []
    with op(path, 'rt') as fh:
        for line in fh:
            if line.startswith('>'):
                if cur:
                    seqs.append(''.join(cur))
                cur = []
            else:
                cur.append(line.strip().upper())
    if cur:
        seqs.append(''.join(cur))
    return seqs


def stats(seqs):
    lens = sorted((len(s) for s in seqs), reverse=True)
    total = sum(lens)
    acc, n50, l50 = 0, 0, 0
    for i, n in enumerate(lens, 1):
        acc += n
        if acc * 2 >= total:
            n50, l50 = n, i
            break
    joined = ''.join(seqs)
    gc = joined.count('G') + joined.count('C')
    acgt = gc + joined.count('A') + joined.count('T')
    return dict(contigs=len(lens), total_length=total, N50=n50, L50=l50, max_contig=lens[0],
                gc_acgt=round(100 * gc / acgt, 4), gc_all=round(100 * gc / total, 4),
                n_count=joined.count('N'))


def main():
    gdir, out = Path(sys.argv[1]), Path(sys.argv[2])
    files = sorted(list(gdir.glob('*.fa.gz')) + list(gdir.glob('*.fa')))
    cols = ['catalog_key', 'contigs', 'total_length', 'N50', 'L50', 'max_contig', 'gc_acgt', 'gc_all', 'n_count']
    with open(out, 'w') as fh:
        fh.write('\t'.join(cols) + '\n')
        for f in files:
            key = re.sub(r'\.fa(\.gz)?$', '', f.name)
            s = stats(read_fasta(f))
            fh.write('\t'.join([key] + [str(s[c]) for c in cols[1:]]) + '\n')
    print(f'{len(files)} genomes -> {out}')


if __name__ == '__main__':
    main()
