#!/usr/bin/env python3
"""Replace the isolate genome files of this package by those of a RAK-PR catalogue release.

A release folder holds genomes/<genome_id>.fa and catalogue.tsv. An isolate is replaced when the release has a
whole single-organism assembly under its culture name. Isolates that the release holds only as bins, the
isolates sequenced for this study alone and the enrichment genomes keep their files. Writes the new checksums
to data/genome_files.tsv and a report (scripts/genomes_from_catalogue.report.tsv). Protein sets and models of
replaced genomes are then out of date; parts A and C of the reproduction rebuild them."""
import argparse, csv, gzip, hashlib, shutil
from pathlib import Path
ap = argparse.ArgumentParser(); ap.add_argument('--catalogue', required=True); ap.add_argument('--package', default='.')
a = ap.parse_args(); rel, pkg = Path(a.catalogue), Path(a.package)
cat = {r['genome_id']: r for r in csv.DictReader(open(rel / 'catalogue.tsv'), delimiter='\t')}
tab = pkg / 'data/genome_files.tsv'
rows = list(csv.DictReader(open(tab), delimiter='\t')); fields = list(rows[0].keys())
report = []
for r in rows:
    g = r['genome_id']; src = rel / 'genomes' / f'{g}.fa'
    if r['genome_type'] != 'WGS': continue
    if g not in cat or not src.exists():
        report.append((g, 'kept', 'no single-organism assembly of this culture in the release')); continue
    dst = pkg / r['assembly_file']
    with open(src, 'rb') as i, gzip.GzipFile(dst, 'wb', mtime=0) as o: shutil.copyfileobj(i, o)
    r['assembly_sha256'] = hashlib.sha256(src.read_bytes()).hexdigest()   # of the uncompressed sequence file
    report.append((g, 'replaced', cat[g]['quality_tier']))
with open(tab, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=fields, delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)
with open(pkg / 'scripts/genomes_from_catalogue.report.tsv', 'w', newline='') as fh:
    w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['genome_id', 'action', 'note']); w.writerows(report)
print(sum(x[1] == 'replaced' for x in report), 'replaced;', sum(x[1] == 'kept' for x in report), 'kept')
