#!/usr/bin/env python3
"""Build the reproduced marker and trait tables from the collected part-A outputs.

Usage: build_trait_table.py RESULTS_DIR PACKAGE_ROOT

Inputs (RESULTS_DIR): target_hits.tsv, pfam_rubisco_hits.tsv, ko_counts.tsv.gz, gtdbtk_summary.tsv
Inputs (PACKAGE_ROOT): data/genome_files.tsv (site, source, microhabitat: study design, not re-derived);
  analyses-ibex/10_comment_analyses/ko_thresh.tsv and analyses-ibex/12_phylo_trait/scripts/
  new_ko_thresh.tsv (KOfam thresholds and score types used by the original marker calls);
  analyses-ibex/12_phylo_trait/trait_table.tsv (only for the five metabolic-model traits, which
  belong to part C and are carried over unchanged).
Outputs (RESULTS_DIR):
  marker_calls.tsv   per genome: presence of every targeted KO (original rule: best full-sequence or
                     best domain score >= KO threshold, as declared by the ko_list score type),
                     the same KOs from the full KofamScan run, and the derived marker summaries
  trait_table.tsv    the twelve-trait table in the layout of analyses-ibex/12_phylo_trait/trait_table.tsv
  trait_table_columns.tsv  provenance of every trait column
"""
import csv, gzip, sys
from collections import defaultdict
from pathlib import Path

res, pkg = Path(sys.argv[1]), Path(sys.argv[2])


def tsv(p):
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


gf = tsv(pkg / 'data/genome_files.tsv')
keys = [r['catalog_key'] for r in gf]
meta = {r['catalog_key']: r for r in gf}

thr, stype, name = {}, {}, {}
for f in [pkg / 'analyses-ibex/10_comment_analyses/ko_thresh.tsv', pkg / 'analyses-ibex/12_phylo_trait/scripts/new_ko_thresh.tsv']:
    for r in tsv(f):
        thr[r['knum']] = float(r['threshold']); stype[r['knum']] = r['score_type']
for line in open(pkg / 'analyses-ibex/10_comment_analyses/target_kos.txt'):
    p = line.rstrip('\n').split('\t'); name[p[0]] = p[2]
name.update({'K03502': 'umuC', 'K03503': 'umuD', 'K00368': 'nirK', 'K15864': 'nirS', 'K03199': 'virB4', 'K03205': 'virD4'})
KOS = list(name)

# original rule on the targeted hmmsearch
present = defaultdict(set)
for r in tsv(res / 'target_hits.tsv'):
    ko = r['query']
    if ko not in thr:
        continue
    s = float(r['full_score']) if stype[ko] == 'full' else float(r['best_dom_score'])
    if s >= thr[ko]:
        present[r['catalog_key']].add(ko)

# full KofamScan (gene counts above threshold)
kc = defaultdict(dict)
p = res / 'ko_counts.tsv.gz'
have_kofam = p.exists()
if have_kofam:
    with gzip.open(p, 'rt') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            kc[r['catalog_key']][r['KO']] = int(r['n_genes'])

# Pfam RuBisCO
pf = defaultdict(lambda: defaultdict(set))
for r in tsv(res / 'pfam_rubisco_hits.tsv'):
    pf[r['catalog_key']][r['pfam_name']].add(r['protein'])

# taxonomy (re-run)
cls = {}
if (res / 'gtdbtk_summary.tsv').exists():
    for r in tsv(res / 'gtdbtk_summary.tsv'):
        c = [x for x in r['classification'].split(';') if x.startswith('c__')]
        cls[r['user_genome']] = c[0][3:] if c else 'NA'


def H(k, *kos):
    return int(any(x in present[k] for x in kos))


def K(k, *kos):
    return int(any(kc[k].get(x, 0) > 0 for x in kos))


oxy = ['K02703', 'K02704', 'K02705', 'K02706', 'K02689', 'K02690']
anoxy = ['K08928', 'K08929']
kup = ['K03499', 'K03498', 'K05808', 'K09696', 'K09697', 'K01546', 'K01547', 'K01548', 'K03549']
ect = ['K06718', 'K00836', 'K06720']; bet = ['K00108', 'K00130']
sko = ['K11180', 'K11181', 'K17222', 'K17224', 'K17225', 'K17223', 'K17226', 'K17227', 'K00394', 'K00395',
       'K00958', 'K03119', 'K00299', 'K17218', 'K17229', 'K08352']
sox5 = ['K17222', 'K17224', 'K17223', 'K17226', 'K17227']

cols = ['catalog_key', 'genome_id', 'site', 'source', 'class_gtdbtk_rerun'] + [f'{name[k]}_{k}' for k in KOS] + \
       ['any_oxygenic_PS', 'any_anoxygenic_RC', 'any_K_uptake', 'any_ectoine', 'any_betaine', 'any_saltout',
        'K_uptake_and_saltout', 'S_gene_load', 'PF02788_proteins', 'PF00016_proteins', 'PF00101_proteins',
        'PF02788_and_prk_K00855_kofam', 'rbcL_K01601_kofam', 'prk_K00855_kofam', 'soxABXYZ_complete_kofam',
        'nifHDK_kofam', 'nifENX_kofam', 'dsrAB_kofam_full'] + \
       [f'kofam_full_{name[k]}_{k}' for k in KOS]
with open(res / 'marker_calls.tsv', 'w') as fh:
    w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols)
    for k in keys:
        m = meta[k]
        row = [k, m['genome_id'], m['site'], m['genome_type'], cls.get(k, 'NA')] + [H(k, x) for x in KOS]
        so = int(any(H(k, x) for x in ect + bet))
        row += [int(any(H(k, x) for x in oxy)), int(any(H(k, x) for x in anoxy)), int(any(H(k, x) for x in kup)),
                int(any(H(k, x) for x in ect)), int(any(H(k, x) for x in bet)), so,
                int(so and any(H(k, x) for x in kup)), sum(H(k, x) for x in sko),
                len(pf[k]['RuBisCO_large_N']), len(pf[k]['RuBisCO_large']), len(pf[k]['RuBisCO_small'])]
        if have_kofam:
            row += [int(len(pf[k]['RuBisCO_large_N']) > 0 and K(k, 'K00855')), K(k, 'K01601'), K(k, 'K00855'),
                    int(all(kc[k].get(x, 0) > 0 for x in sox5)),
                    int(all(kc[k].get(x, 0) > 0 for x in ['K02588', 'K02586', 'K02591'])),
                    int(all(kc[k].get(x, 0) > 0 for x in ['K02587', 'K02592', 'K02596'])),
                    K(k, 'K11180', 'K11181')] + [K(k, x) for x in KOS]
        else:
            row += ['NA'] * (7 + len(KOS))
        w.writerow(row)

# twelve-trait table
orig = {r['catalog_key']: r for r in tsv(pkg / 'analyses-ibex/12_phylo_trait/trait_table.tsv')}
TR = ['umuC_tls', 'ectoine', 'kdp_potassium', 'cysteate', 'taurine_dox', 'dsrAB', 'sox_thiosulf',
      'nif_nitrogenase', 'rubisco_cbb', 'hyd_nife', 't4ss_conj', 'nir_denit']
MODEL = ['cysteate', 'sox_thiosulf', 'nif_nitrogenase', 'rubisco_cbb', 'hyd_nife']
with open(res / 'trait_table.tsv', 'w') as fh:
    w = csv.writer(fh, delimiter='\t', lineterminator='\n')
    w.writerow(['catalog_key', 'site', 'class', 'source', 'microhabitat'] + TR)
    for k in keys:
        m = meta[k]
        t = {'umuC_tls': H(k, 'K03502'), 'ectoine': H(k, 'K06720'), 'kdp_potassium': H(k, 'K01547'),
             'taurine_dox': H(k, 'K03119'), 'dsrAB': H(k, 'K11180', 'K11181'),
             't4ss_conj': H(k, 'K03199', 'K03205'), 'nir_denit': H(k, 'K00368', 'K15864')}
        for c in MODEL:
            t[c] = orig[k][c]
        w.writerow([k, m['site'], cls.get(k, 'NA'), m['genome_type'], m['microhabitat']] + [t[c] for c in TR])
with open(res / 'trait_table_columns.tsv', 'w') as fh:
    fh.write('column\tprovenance\n')
    fh.write('site,source,microhabitat\tstudy design (data/genome_files.tsv)\n')
    fh.write('class\tGTDB-Tk 2.5.2 / R226 re-run (gtdbtk_summary.tsv)\n')
    for c, ko in [('umuC_tls', 'K03502'), ('ectoine', 'K06720'), ('kdp_potassium', 'K01547'), ('taurine_dox', 'K03119'),
                  ('dsrAB', 'K11180|K11181'), ('t4ss_conj', 'K03199|K03205'), ('nir_denit', 'K00368|K15864')]:
        fh.write(f'{c}\tre-run: Prodigal 2.6.3 proteins, hmmsearch KOfam {ko}, original thresholds and score types\n')
    for c in MODEL:
        fh.write(f'{c}\tNOT re-run in part A: copied from analyses-ibex/12_phylo_trait/trait_table.tsv (metabolic models, part C); MR59-10 has no model (archived value kept)\n')
print('wrote marker_calls.tsv, trait_table.tsv')
