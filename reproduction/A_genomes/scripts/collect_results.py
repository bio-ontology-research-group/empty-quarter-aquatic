#!/usr/bin/env python3
"""Collect the per-genome outputs of jobs 01-07 into compact tables.

Usage: collect_results.py WORK_DIR OUT_DIR [ORIGINAL_PROTEIN_DIR]

Reads WORK_DIR/{keys.txt,tables,genes,kofam,prokka} and writes to OUT_DIR:
  checkm2_quality_report.tsv, gtdbtk_summary.tsv, drep_Cdb.csv, drep_Wdb.csv (copies)
  genome_stats.tsv            assembly statistics (01_stage)
  genes_summary.tsv           Prodigal gene counts, 16S rRNA calls, comparison with original proteins
  target_hits.tsv             best full/domain score per genome and KO for the targeted KOfam subsets
                              (same layout as analyses-ibex/10_comment_analyses/all_hits.tsv)
  pfam_rubisco_hits.tsv       one row per protein x Pfam RuBisCO domain (GA cut-off)
  kofam_significant.tsv.gz    KofamScan hits above the KO-specific threshold (genome, gene, KO, score, threshold)
  ko_counts.tsv.gz            long table genome, KO, number of genes above threshold
"""
import csv, gzip, re, shutil, sys
from pathlib import Path

work, out = Path(sys.argv[1]), Path(sys.argv[2])
orig_prot = Path(sys.argv[3]) if len(sys.argv) > 3 else None
out.mkdir(parents=True, exist_ok=True)
keys = [k.strip() for k in open(work / 'keys.txt') if k.strip()]

for name in ['genome_stats.tsv', 'checkm2_quality_report.tsv', 'drep_Cdb.csv', 'drep_Wdb.csv',
             'drep_Bdb.csv', 'drep_Ndb.csv']:
    p = work / 'tables' / name
    if p.exists():
        shutil.copy(p, out / name)

# GTDB-Tk: bacterial and archaeal summaries merged
rows, header = [], None
for f in sorted((work / 'gtdbtk').glob('gtdbtk.*.summary.tsv')):
    with open(f) as fh:
        r = list(csv.reader(fh, delimiter='\t'))
    header = header or r[0]
    rows += r[1:]
if header:
    with open(out / 'gtdbtk_summary.tsv', 'w') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(header); w.writerows(rows)


def faa_records(path):
    op = gzip.open if str(path).endswith('.gz') else open
    recs = []
    with op(path, 'rt') as fh:
        for line in fh:
            if line.startswith('>'):
                p = line[1:].split(' # ')
                contig = p[0].rsplit('_', 1)[0]
                recs.append((contig, int(p[1]), int(p[2]), int(p[3])))
    return recs


# genes, rRNA, comparison with original protein sets
g = open(out / 'genes_summary.tsv', 'w')
g.write('catalog_key\tn_proteins\tn_16S\tn_16S_full\tmax_16S_len\tn_23S\tn_5S\t'
        'orig_n_proteins\tidentical_gene_coordinates\tshared_genes\n')
for k in keys:
    faa = work / 'genes' / 'faa' / f'{k}.faa'
    recs = faa_records(faa) if faa.exists() else []
    n16 = nfull = n23 = n5 = 0; mx = 0
    rr = work / 'genes' / 'rrna' / f'{k}.gff'
    if rr.exists():
        for line in open(rr):
            if line.startswith('#') or not line.strip():
                continue
            c = line.rstrip('\n').split('\t')
            prod = c[8]
            L = int(c[4]) - int(c[3]) + 1
            if '16S' in prod:
                n16 += 1; mx = max(mx, L)
                if 'partial' not in prod:
                    nfull += 1
            elif '23S' in prod:
                n23 += 1
            elif '5S' in prod:
                n5 += 1
    on = ident = shared = ''
    if orig_prot:
        of = orig_prot / f'{k}.faa.gz'
        if of.exists():
            o = faa_records(of)
            on = len(o); shared = len(set(o) & set(recs)); ident = int(set(o) == set(recs))
    g.write(f'{k}\t{len(recs)}\t{n16}\t{nfull}\t{mx}\t{n23}\t{n5}\t{on}\t{ident}\t{shared}\n')
g.close()

# targeted KOfam subsets (original parsing: best full and best domain score per KO)
with open(out / 'target_hits.tsv', 'w') as fh:
    fh.write('catalog_key\ttarget\tquery\tfull_score\tbest_dom_score\tsubset\n')
    for k in keys:
        for db in ['target', 'new_target']:
            p = work / 'genes' / 'target' / f'{k}.{db}.best.tsv'
            if p.exists():
                for line in open(p):
                    if line.strip():
                        fh.write(line.rstrip('\n') + f'\t{db}\n')

# Pfam RuBisCO domains
with open(out / 'pfam_rubisco_hits.tsv', 'w') as fh:
    fh.write('catalog_key\tprotein\tcontig\tpfam_name\tpfam_acc\tfull_evalue\tfull_score\tdom_ievalue\tdom_score\thmm_from\thmm_to\n')
    for k in keys:
        p = work / 'genes' / 'pfam' / f'{k}.rubisco.domtbl'
        if not p.exists():
            continue
        for line in open(p):
            if line.startswith('#'):
                continue
            c = line.split()
            fh.write('\t'.join([k, c[0], c[0].rsplit('_', 1)[0], c[3], c[4], c[6], c[7], c[12], c[13], c[15], c[16]]) + '\n')

# KofamScan significant hits
counts = {}
with gzip.open(out / 'kofam_significant.tsv.gz', 'wt') as fh:
    fh.write('catalog_key\tgene\tKO\tthreshold\tscore\tevalue\n')
    for k in keys:
        p = work / 'kofam' / f'{k}.kofam.tsv.gz'
        if not p.exists():
            continue
        with gzip.open(p, 'rt') as kf:
            for line in kf:
                if not line.startswith('*'):
                    continue
                c = line.rstrip('\n').split('\t')
                # detail-tsv: sig, gene, KO, thrshld, score, E-value, definition
                fh.write('\t'.join([k, c[1], c[2], c[3], c[4], c[5]]) + '\n')
                counts[(k, c[2])] = counts.get((k, c[2]), 0) + 1
with gzip.open(out / 'ko_counts.tsv.gz', 'wt') as fh:
    fh.write('catalog_key\tKO\tn_genes\n')
    for (k, ko), n in sorted(counts.items()):
        fh.write(f'{k}\t{ko}\t{n}\n')
print('collected', len(keys), 'genomes into', out)
