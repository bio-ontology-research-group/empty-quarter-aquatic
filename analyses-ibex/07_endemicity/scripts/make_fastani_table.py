#!/usr/bin/env python3
"""Build results/endemicity_per_genome_fastani.tsv (genome-level fastANI vs GTDB R226 species representatives).

Usage: make_fastani_table.py PER_GENOME_TSV
PER_GENOME_TSV is reproduction/B_comparative/results/endemicity/endemicity_per_genome.tsv
(columns fastani_ani, fastani_af, fastani_class). Genomes absent from the old
endemicity_per_genome_gtdb.tsv (MR59-10, not evaluated in the manuscript) are skipped.
Classes: cosmopolitan (ANI>=95, AF>=30), regional (80<=ANI<95), unmatched (no hit >=80).
"""
import csv, sys
from pathlib import Path
RES = Path(__file__).resolve().parent.parent / 'results'
old = {r['genome']: r for r in csv.DictReader((RES / 'endemicity_per_genome_gtdb.tsv').open(), delimiter='\t')}
cols = ['catalog_key', 'genome', 'source', 'site', 'gtdb_taxon', 'class', 'best_ani', 'best_af_query', 'endemicity']
out = []
for r in csv.DictReader(open(sys.argv[1]), delimiter='\t'):
    if r['genome'] not in old:
        continue
    o = old[r['genome']]
    ani = r['fastani_ani'].strip(); af = r['fastani_af'].strip()
    a = float(ani) if ani not in ('', 'NA') else None
    f = float(af) if af not in ('', 'NA') else None
    cls = 'unmatched' if a is None or a < 80 else ('cosmopolitan' if a >= 95 and (f or 0) >= 30 else 'regional')
    assert cls == r['fastani_class'].strip(), r['genome']
    out.append({'catalog_key': o['catalog_key'], 'genome': r['genome'], 'source': o['source'], 'site': o['site'],
                'gtdb_taxon': o['gtdb_taxon'], 'class': o['class'], 'best_ani': ani or 'NA',
                'best_af_query': af or 'NA', 'endemicity': cls})
assert len(out) == 210
with (RES / 'endemicity_per_genome_fastani.tsv').open('w', newline='') as fh:
    w = csv.DictWriter(fh, cols, delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(out)
