#!/usr/bin/env python3
"""Verify that the genome, protein and model files in data/ are the files analysed.

Each gzip member is decompressed and its SHA-256 compared with the checksum that
was recorded for the analysed file on the KAUST IBEX cluster
(provenance/ibex-file-manifest.tsv). The index data/genome_files.tsv links the
catalogue key of every genome to its three files.
"""
import csv, gzip, hashlib, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SUB = {'assembly': ('genomes', '.fa.gz'), 'protein': ('proteins', '.faa.gz'), 'model': ('models', '.xml.gz')}

def main():
    rows = [r for r in csv.DictReader(open(ROOT / 'provenance/ibex-file-manifest.tsv'), delimiter='\t')
            if r['kind'] in SUB]
    counts = {k: 0 for k in SUB}
    for r in rows:
        d, ext = SUB[r['kind']]
        p = ROOT / 'data' / d / (r['id'] + ext)
        assert p.exists(), f'missing {p}'
        h = hashlib.sha256()
        with gzip.open(p, 'rb') as f:
            for chunk in iter(lambda: f.read(1 << 20), b''):
                h.update(chunk)
        assert h.hexdigest() == r['sha256'], f'checksum mismatch for {p}'
        counts[r['kind']] += 1
    assert counts == {'assembly': 211, 'protein': 211, 'model': 210}, counts
    print(f"Verified {counts['assembly']} assemblies, {counts['protein']} protein sets and "
          f"{counts['model']} metabolic models against the recorded checksums.")

if __name__ == '__main__':
    sys.exit(main())
