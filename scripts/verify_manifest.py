#!/usr/bin/env python3
"""Verify (default) or rewrite (--write) MANIFEST.tsv: path, size and SHA-256 of every file."""
import hashlib, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SKIP = {'MANIFEST.tsv', 'provenance/audit-results.json', 'provenance/rakpr-concordance.json', 'provenance/rakpr-concordance.tsv'}

def files():
    out = subprocess.run(['git', 'ls-files', '-co', '--exclude-standard'], cwd=ROOT, capture_output=True, text=True, check=True).stdout
    return sorted(p for p in out.splitlines() if p not in SKIP and (ROOT / p).is_file())

def digest(p):
    h = hashlib.sha256()
    with open(ROOT / p, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()

if '--write' in sys.argv:
    lines = ['relative_path\tsize_bytes\tsha256'] + [f'{p}\t{(ROOT / p).stat().st_size}\t{digest(p)}' for p in files()]
    (ROOT / 'MANIFEST.tsv').write_text('\n'.join(lines) + '\n')
    print(f'Wrote MANIFEST.tsv with {len(lines) - 1} files.')
else:
    rows = [l.split('\t') for l in (ROOT / 'MANIFEST.tsv').read_text().splitlines()[1:]]
    for p, size, sha in rows:
        assert (ROOT / p).is_file(), f'missing {p}'
        assert (ROOT / p).stat().st_size == int(size) and digest(p) == sha, f'changed {p}'
    print(f'Verified {len(rows)} files against MANIFEST.tsv.')
