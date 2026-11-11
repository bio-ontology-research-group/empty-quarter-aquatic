#!/usr/bin/env python3
"""Recompute comparison.tsv for the part-A (genome-level) re-execution and check it.

Reads the reproduced tables in results/, the archived original tables of the package
(provenance/evidence, analyses-ibex, Supplementary_Tables_S1_to_S15.xlsx) and the values stated in
the manuscript (hard-coded below with their file:line), and writes comparison.tsv with one row per
manuscript quantity in scope plus per-genome agreement rates.

Every quantity is computed by the same function from the original tables and from the re-run, so
the two columns differ only in their input. A row is
  reproduced                  reproduced value equals the manuscript value at the manuscript's precision
  reproduced within tolerance |reproduced - manuscript| <= tolerance given in the row
  differs                     otherwise
  not re-run                  no reproduced value (reason in the note)
Exit status 1 if a row 'differs' (or a per-genome agreement falls below its floor) without being
listed in expected_differences.tsv, 0 otherwise. Requires Python >= 3.10 and openpyxl.
Usage: python3 check_reproduction.py [--results DIR] [--out comparison.tsv]
"""
import argparse, csv, gzip, math, statistics as st, sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ap = argparse.ArgumentParser()
ap.add_argument('--results', type=Path, default=HERE / 'results')
ap.add_argument('--out', type=Path, default=HERE / 'comparison.tsv')
ap.add_argument('--expected', type=Path, default=HERE / 'expected_differences.tsv')
args = ap.parse_args()
RES = args.results
R = 'sections/03_results.tex'; M = 'sections/02_methods.tex'; S = 'sections/supplement.tex'
A = 'sections/00_abstract.tex'; RD = 'sections/replicon-details.tex'; DI = 'sections/04_discussion.tex'


def tsv(p, delim='\t'):
    op = gzip.open if str(p).endswith('.gz') else open
    with op(p, 'rt') as fh:
        return list(csv.DictReader(fh, delimiter=delim))


def rank(tax, r):
    for x in (tax or '').split(';'):
        if x.startswith(r + '__'):
            return x[3:]
    return ''


def mwu_p(a, b):
    """Two-sided Mann-Whitney U, normal approximation with tie correction (as the original analyze.py)."""
    na, nb = len(a), len(b)
    comb = sorted([(v, 0) for v in a] + [(v, 1) for v in b])
    ranks = [0.0] * len(comb); i = 0
    while i < len(comb):
        j = i
        while j + 1 < len(comb) and comb[j + 1][0] == comb[i][0]:
            j += 1
        for t in range(i, j + 1):
            ranks[t] = (i + j + 2) / 2.0
        i = j + 1
    ra = sum(r for r, (v, g) in zip(ranks, comb) if g == 0)
    ua = ra - na * (na + 1) / 2.0; u = min(ua, na * nb - ua)
    n = na + nb; tie = sum(t ** 3 - t for t in Counter(v for v, _ in comb).values())
    sd = math.sqrt((na * nb / 12.0) * ((n + 1) - tie / (n * (n - 1))))
    z = (u - na * nb / 2.0) / sd
    return math.erfc(abs(z) / math.sqrt(2))


# ---------------------------------------------------------------- design metadata (not re-derived)
GF = tsv(ROOT / 'data/genome_files.tsv')
KEYS = [r['catalog_key'] for r in GF]
SITE = {r['catalog_key']: r['site'] for r in GF}
SRC = {r['catalog_key']: r['genome_type'] for r in GF}
GID = {r['catalog_key']: r['genome_id'] for r in GF}
KEY_OF = {v: k for k, v in GID.items()}

# ---------------------------------------------------------------- original dataset
def load_original():
    D = {k: {} for k in KEYS}
    q = {r['Name']: r for r in tsv(ROOT / 'provenance/evidence/checkm2-quality.tsv')}
    xw = {r['aquatic_catalog_key']: r for r in tsv(ROOT / 'provenance/evidence/rakpr-isolate-crosswalk.tsv')}
    for k in KEYS:
        if k in q:
            D[k]['comp'], D[k]['cont'] = float(q[k]['Completeness']), float(q[k]['Contamination'])
        elif k in xw:  # MR59-10: CheckM2 run of 03_drep_run211 (RECONCILE_RESULT.md), recorded in the crosswalk
            D[k]['comp'], D[k]['cont'] = float(xw[k]['aquatic_flye_checkm2_comp']), float(xw[k]['aquatic_flye_checkm2_cont'])
    meta = {r['GenomeID']: r for r in tsv(ROOT / 'provenance/evidence/genome-metadata.tsv')}
    for k in KEYS:
        D[k]['tax'] = meta[GID[k]]['GTDB classification']
    for r in tsv(ROOT / 'provenance/evidence/drep-clusters.csv', ','):
        D[r['genome'].removesuffix('.fa')]['cluster'] = r['secondary_cluster']
    for r in tsv(ROOT / 'provenance/evidence/drep-representatives.csv', ','):
        D[r['genome'].removesuffix('.fa')]['rep'] = True
    ss = {r['catalog_key']: r for r in tsv(ROOT / 'analyses-ibex/10_comment_analyses/seqstats.tsv')}
    for k in KEYS:
        if k in ss:
            D[k].update(size=int(ss[k]['sum_len']), gc=float(ss[k]['GC']), contigs=int(ss[k]['num_seqs']), n50=int(ss[k]['N50']))
    tt = {r['catalog_key']: r for r in tsv(ROOT / 'analyses-ibex/12_phylo_trait/trait_table.tsv')}
    for k in KEYS:
        D[k]['traits'] = {c: int(v) for c, v in tt[k].items() if c not in ('catalog_key', 'site', 'class', 'source', 'microhabitat')}
    # targeted KO presence with the original thresholds
    thr, sty = {}, {}
    for f in [ROOT / 'analyses-ibex/10_comment_analyses/ko_thresh.tsv', ROOT / 'analyses-ibex/12_phylo_trait/scripts/new_ko_thresh.tsv']:
        for r in tsv(f):
            thr[r['knum']] = float(r['threshold']); sty[r['knum']] = r['score_type']
    pres = defaultdict(set); scores = {}
    for f in [ROOT / 'analyses-ibex/10_comment_analyses/all_hits.tsv', ROOT / 'analyses-ibex/12_phylo_trait/new_hits.tsv']:
        for r in tsv(f):
            ko = r['query']
            if ko in thr:
                s = float(r['full_score']) if sty[ko] == 'full' else float(r['best_dom_score'])
                scores[(r['catalog_key'], ko)] = s
                if s >= thr[ko]:
                    pres[r['catalog_key']].add(ko)
    for k in KEYS:
        D[k]['kos'] = pres[k]
    rub = defaultdict(int)
    for r in tsv(ROOT / 'analyses-ibex/04_plasmid_hgt/rubisco_contig_class.tsv'):
        if r['target_gene'] == 'rbcL':
            rub[r['key']] += 1
    for k in KEYS:
        D[k]['pf02788'] = rub[k]
    return D, thr, sty, scores


# ---------------------------------------------------------------- reproduced dataset
def load_reproduced():
    D = {k: {} for k in KEYS}
    have = set()
    p = RES / 'checkm2_quality_report.tsv'
    if p.exists():
        have.add('checkm2')
        for r in tsv(p):
            D[r['Name']].update(comp=float(r['Completeness']), cont=float(r['Contamination']))
    p = RES / 'gtdbtk_summary.tsv'
    if p.exists():
        have.add('gtdbtk')
        for r in tsv(p):
            D[r['user_genome']]['tax'] = r['classification']
    p = RES / 'drep_Cdb.csv'
    if p.exists():
        have.add('drep')
        for r in tsv(p, ','):
            D[r['genome'].removesuffix('.fa')]['cluster'] = r['secondary_cluster']
        for r in tsv(RES / 'drep_Wdb.csv', ','):
            D[r['genome'].removesuffix('.fa')]['rep'] = True
    have.add('stats')
    for r in tsv(RES / 'genome_stats.tsv'):
        D[r['catalog_key']].update(size=int(r['total_length']), gc=float(r['gc_all']), contigs=int(r['contigs']), n50=int(r['N50']))
    p = RES / 'marker_calls.tsv'
    if p.exists():
        have.add('markers')
        for r in tsv(p):
            k = r['catalog_key']
            D[k]['kos'] = {c.rsplit('_', 1)[1] for c, v in r.items() if c.count('_') == 1 and c.split('_')[1].startswith('K') and v == '1'}
            D[k]['pf02788'] = int(r['PF02788_proteins'])
            D[k]['markers'] = r
    p = RES / 'trait_table.tsv'
    if p.exists():
        for r in tsv(p):
            D[r['catalog_key']]['traits'] = {c: int(v) for c, v in r.items() if c not in ('catalog_key', 'site', 'class', 'source', 'microhabitat') and v not in ('NA', '')}
    p = RES / 'genes_summary.tsv'
    if p.exists():
        have.add('genes')
        for r in tsv(p):
            D[r['catalog_key']]['s16_full'] = int(r['n_16S_full']) > 0
            D[r['catalog_key']]['genes'] = r
    return D, have


# ---------------------------------------------------------------- quantities from one dataset
CLASSES = ['Gammaproteobacteria', 'Bacilli', 'Alphaproteobacteria', 'Bacteroidia', 'Actinomycetes', 'Bradymonadia', 'Rhodothermia']


def summarize(D):
    V = {}
    ks = KEYS
    has = lambda f: all(f in D[k] for k in ks)
    W = [k for k in ks if SRC[k] == 'WGS']; G = [k for k in ks if SRC[k] == 'MAG']
    if has('comp'):
        ok = [k for k in ks if D[k]['comp'] >= 50 and D[k]['cont'] <= 10]
        V['pass_qc'] = len(ok)
        V['pass_qc_wgs'] = sum(SRC[k] == 'WGS' for k in ok); V['pass_qc_mag'] = sum(SRC[k] == 'MAG' for k in ok)
        V['mean_comp_wgs'] = st.mean(D[k]['comp'] for k in W)
        V['min_comp_wgs'] = min(D[k]['comp'] for k in W); V['max_comp_wgs'] = max(D[k]['comp'] for k in W)
        V['mean_cont_wgs'] = st.mean(D[k]['cont'] for k in W)
        V['mean_comp_mag'] = st.mean(D[k]['comp'] for k in G)
        V['strict_mag'] = sum(D[k]['comp'] > 90 and D[k]['cont'] < 5 for k in G)
        V['strict_wgs'] = sum(D[k]['comp'] > 90 and D[k]['cont'] < 5 for k in W)
        V['mq_mag'] = sum(D[k]['comp'] >= 50 and D[k]['cont'] <= 10 for k in G) - V['strict_mag']
        gunc = [KEY_OF[g] for g in ['MR59-1', 'MR59-77', 'MR59-83', 'MR60-6', 'MR60-9']]
        V['gunc5_comp_range'] = (min(D[k]['comp'] for k in gunc), max(D[k]['comp'] for k in gunc))
        V['gunc5_cont_range'] = (min(D[k]['cont'] for k in gunc), max(D[k]['cont'] for k in gunc))
    if has('tax'):
        cl = {k: rank(D[k]['tax'], 'c') for k in ks}
        sp = {k: rank(D[k]['tax'], 's') for k in ks}
        ge = {k: rank(D[k]['tax'], 'g') for k in ks}
        fa = {k: rank(D[k]['tax'], 'f') for k in ks}
        V['n_classes'] = len(set(cl.values()))
        V['no_family'] = sum(not fa[k] for k in ks)
        un = [k for k in ks if not sp[k]]
        V['sp_unassigned'] = len(un); V['sp_unassigned_pct'] = 100 * len(un) / len(ks)
        V['sp_assigned'] = len(ks) - len(un); V['sp_assigned_pct'] = 100 * (len(ks) - len(un)) / len(ks)
        V['genus_unassigned'] = sum(not ge[k] for k in ks); V['genus_unassigned_pct'] = 100 * V['genus_unassigned'] / len(ks)
        V['sp_un_mag_pct'] = 100 * sum(not sp[k] for k in G) / len(G)
        V['sp_un_wgs_pct'] = 100 * sum(not sp[k] for k in W) / len(W)
        V['sp_un_wgs'] = sum(not sp[k] for k in W); V['sp_un_mag'] = sum(not sp[k] for k in G)
        V['sp_un_gamma_alpha_pct'] = 100 * sum(cl[k] in ('Gammaproteobacteria', 'Alphaproteobacteria') for k in un) / len(un)
        for s in ['S59', 'S60']:
            ss = [k for k in ks if SITE[k] == s]
            V[f'sp_un_{s}_pct'] = 100 * sum(not sp[k] for k in ss) / len(ss)
        gen = defaultdict(set)
        for k in ks:
            if ge[k]:
                gen[ge[k]].add(SITE[k])
        V['named_genera'] = len(gen); V['genera_one_site'] = sum(len(v) == 1 for v in gen.values())
        V['genera_one_site_pct'] = 100 * V['genera_one_site'] / V['named_genera']
        for g in ['Salinivibrio', 'Idiomarina', 'Halomonas', 'Vreelandella', 'Marinobacter']:
            V[f'genus_S59_{g}'] = sum(ge[k] == g and SITE[k] == 'S59' for k in ks)
        for c in CLASSES:
            for s in ['S59', 'S60']:
                V[f'cls_{c}_{s}'] = sum(cl[k] == c and SITE[k] == s for k in ks)
            V[f'cls_{c}_total'] = sum(cl[k] == c for k in ks)
            for src, grp in [('WGS', W), ('MAG', G)]:
                sub = [k for k in grp if cl[k] == c]
                for s in ['S59', 'S60']:
                    V[f'{src}_{c}_{s}'] = sum(SITE[k] == s for k in sub)
                V[f'{src}_{c}_n'] = len(sub)
                V[f'{src}_{c}_unsp'] = sum(not sp[k] for k in sub)
                if sub and has('comp'):
                    V[f'{src}_{c}_meancomp'] = st.mean(D[k]['comp'] for k in sub)
                if sub and has('size'):
                    V[f'{src}_{c}_medsize'] = st.median(D[k]['size'] for k in sub) / 1e6
        V['MR59-10_class'] = cl[KEY_OF['MR59-10']]
        for src, grp in [('WGS', W), ('MAG', G)]:
            if has('size'):
                V[f'{src}_medsize'] = st.median(D[k]['size'] for k in grp) / 1e6
    if has('cluster'):
        cm = defaultdict(list)
        for k in ks:
            cm[D[k]['cluster']].append(k)
        V['clusters'] = len(cm)
        prov = {c: '+'.join(sorted({SRC[k] for k in v})) for c, v in cm.items()}
        V['cl_wgs_only'] = sum(p == 'WGS' for p in prov.values()); V['cl_mag_only'] = sum(p == 'MAG' for p in prov.values())
        V['cl_both'] = sum(p == 'MAG+WGS' for p in prov.values())
        sites = {c: '+'.join(sorted({SITE[k] for k in v})) for c, v in cm.items()}
        V['cl_site_shared'] = sum(s == 'S59+S60' for s in sites.values())
        V['cl_S59_only'] = sum(s == 'S59' for s in sites.values()); V['cl_S60_only'] = sum(s == 'S60' for s in sites.values())
        V['cl_singletons'] = sum(len(v) == 1 for v in cm.values())
        reps = {c: [k for k in v if D[k].get('rep')] for c, v in cm.items()}
        V['cl_reps_ok'] = all(len(r) == 1 for r in reps.values())
        if has('tax'):
            for c in CLASSES:
                # class of a cluster = class of its representative (Table 3 / audit_manuscript.py convention)
                cc = [x for x, r in reps.items() if r and rank(D[r[0]]['tax'], 'c') == c]
                V[f'sgc_{c}_total'] = len(cc)
                V[f'sgc_{c}_WGS'] = sum(prov[x] == 'WGS' for x in cc); V[f'sgc_{c}_MAG'] = sum(prov[x] == 'MAG' for x in cc)
                V[f'sgc_{c}_both'] = sum(prov[x] == 'MAG+WGS' for x in cc)
        V['_prov'] = {k: prov[D[k]['cluster']] for k in ks}
    if any('gc' in D[k] for k in ks):  # the original seqkit table lacks 2 genomes, as in the original analysis
        wg = [D[k]['gc'] for k in W if 'gc' in D[k]]; mg = [D[k]['gc'] for k in G if 'gc' in D[k]]
        V['gc_med_wgs'] = st.median(wg); V['gc_med_mag'] = st.median(mg); V['gc_p_wgs_mag'] = mwu_p(wg, mg)
        V['gc_n_wgs'] = len(wg)
        if '_prov' in V:
            mo = [D[k]['gc'] for k in ks if V['_prov'][k] == 'MAG' and 'gc' in D[k]]
            V['gc_med_magonly'] = st.median(mo); V['gc_p_wgs_magonly'] = mwu_p(wg, mo)
    if has('traits'):
        for t in ['umuC_tls', 'ectoine', 'kdp_potassium', 'taurine_dox', 'dsrAB', 't4ss_conj', 'nir_denit']:
            for s in ['S59', 'S60']:
                ss = [k for k in ks if SITE[k] == s]
                V[f'tr_{t}_{s}_n'] = sum(D[k]['traits'][t] for k in ss)
                V[f'tr_{t}_{s}_prev'] = V[f'tr_{t}_{s}_n'] / len(ss)
            V[f'tr_{t}_npos'] = V[f'tr_{t}_S59_n'] + V[f'tr_{t}_S60_n']
        if has('tax'):
            gam = [k for k in ks if rank(D[k]['tax'], 'c') == 'Gammaproteobacteria']
            for s in ['S59', 'S60']:
                g = [k for k in gam if SITE[k] == s]
                V[f'ect_gamma_{s}_pct'] = 100 * sum(D[k]['traits']['ectoine'] for k in g) / len(g)
                V[f'nir_gamma_{s}_pct'] = 100 * sum(D[k]['traits']['nir_denit'] for k in g) / len(g)
            t4 = [k for k in ks if SITE[k] == 'S60' and D[k]['traits']['t4ss_conj']]
            V['t4ss_S60_genera'] = sorted({rank(D[k]['tax'], 'g') for k in t4})
    if has('kos'):
        hk = lambda k, *x: any(y in D[k]['kos'] for y in x)
        oxy = ['K02703', 'K02704', 'K02705', 'K02706', 'K02689', 'K02690']
        V['oxygenic'] = sum(hk(k, *oxy) for k in ks); V['anoxygenic'] = sum(hk(k, 'K08928', 'K08929') for k in ks)
        V['rbcL_K01601'] = sum(hk(k, 'K01601') for k in ks); V['prkB_K00855'] = sum(hk(k, 'K00855') for k in ks)
        kup = ['K03499', 'K03498', 'K05808', 'K09696', 'K09697', 'K01546', 'K01547', 'K01548', 'K03549']
        so = ['K06718', 'K00836', 'K06720', 'K00108', 'K00130']
        s59 = [k for k in ks if SITE[k] == 'S59']
        V['S59_Kuptake'] = sum(hk(k, *kup) for k in s59); V['S59_saltout'] = sum(hk(k, *so) for k in s59)
        V['S59_saltout_pct'] = 100 * V['S59_saltout'] / len(s59)
        sko = ['K11180', 'K11181', 'K17222', 'K17224', 'K17225', 'K17223', 'K17226', 'K17227', 'K00394', 'K00395',
               'K00958', 'K03119', 'K00299', 'K17218', 'K17229', 'K08352']
        load = {k: sum(x in D[k]['kos'] for x in sko) for k in ks}
        l59 = [load[k] for k in ks if SITE[k] == 'S59']; l60 = [load[k] for k in ks if SITE[k] == 'S60']
        V['Sload_S59'] = st.mean(l59); V['Sload_S60'] = st.mean(l60); V['Sload_p'] = mwu_p(l59, l60)
        if has('tax'):
            for c, tag in [('Gammaproteobacteria', 'gamma'), ('Bacilli', 'bacilli')]:
                for s in ['S59', 'S60']:
                    V[f'Sload_{tag}_{s}'] = st.mean(load[k] for k in ks if SITE[k] == s and rank(D[k]['tax'], 'c') == c)
    if has('pf02788'):
        pos = [k for k in ks if D[k]['pf02788'] > 0]
        V['pf_genomes'] = len(pos); V['pf_copies'] = sum(D[k]['pf02788'] for k in ks)
        V['pf_S59'] = sum(SITE[k] == 'S59' for k in pos); V['pf_S60'] = sum(SITE[k] == 'S60' for k in pos)
        V['pf_S59_set'] = sorted(GID[k] for k in pos if SITE[k] == 'S59')
        V['_pf_set'] = set(pos)
    if has('s16_full'):
        V['s16'] = sum(D[k]['s16_full'] for k in ks); V['s16_pct'] = 100 * V['s16'] / len(ks)
    return V


O, THR, STY, OSCORE = load_original()
P, HAVE = load_reproduced()
VO, VP = summarize(O), summarize(P)

# ---------------------------------------------------------------- comparison rows
rows = []


def fmt(x):
    if x is None:
        return 'NA'
    if isinstance(x, bool):
        return str(x)
    if isinstance(x, float):
        return f'{x:.4g}' if abs(x) < 1e-3 and x != 0 else f'{x:.4f}'.rstrip('0').rstrip('.')
    if isinstance(x, (tuple, list)):
        return '; '.join(fmt(v) for v in x)
    return str(x)


def decimals(s):
    s = str(s)
    return len(s.split('.')[1]) if '.' in s and s.replace('.', '').replace('-', '').isdigit() else 0


def add(qid, quantity, loc, ms, key=None, tol=None, note='', orig=None, rep=None, mode='round', notrun=None):
    """ms: manuscript value as written (str); key: dict key in VO/VP."""
    o = VO.get(key) if key else orig
    r = VP.get(key) if key else rep
    if notrun:
        status, r = 'not re-run', None; note = (note + '; ' if note else '') + notrun
    elif ms == 'n.s.':
        status = 'informational'
    elif r is None:
        status = 'not re-run'
    else:
        status = compare(ms, r, tol, mode)
    ostat = '' if (o is None or ms == 'n.s.' or notrun) else compare(ms, o, tol, mode)
    rows.append(dict(id=qid, quantity=quantity, location=loc, manuscript=ms, original=fmt(o), reproduced=fmt(r),
                     status=status, tolerance='' if tol is None else str(tol), original_vs_manuscript=ostat, note=note))


def compare(ms, r, tol, mode):
    if mode == 'set':
        return 'reproduced' if sorted(ms) == sorted(r) else 'differs'
    if mode == 'str':
        return 'reproduced' if str(ms) == str(r) else 'differs'
    if mode == 'pexp':  # P value: same order of magnitude and mantissa to the precision written
        m = float(ms)
        if f'{r:.1e}' == f'{m:.1e}':
            return 'reproduced'
        return f'reproduced within tolerance ({tol})' if tol and abs(math.log10(r) - math.log10(m)) <= tol else 'differs'
    if mode == 'range':
        lo, hi = ms
        d = max(decimals(lo), decimals(hi))
        if (round(r[0], d), round(r[1], d)) == (float(lo), float(hi)):
            return 'reproduced'
        if tol is not None and abs(r[0] - float(lo)) <= tol and abs(r[1] - float(hi)) <= tol:
            return f'reproduced within tolerance (±{tol})'
        return 'differs'
    m = float(ms); d = decimals(ms)
    if isinstance(r, bool):
        r = int(r)
    if round(float(r), d) == round(m, d):
        return 'reproduced'
    if tol is not None and abs(float(r) - m) <= tol:
        return f'reproduced within tolerance (±{tol})'
    return 'differs'


NB = 'BV-BRC RASTtk subsystem call (web service, not re-executable from the package)'

# catalogue and quality
add('qc_pass', 'genomes passing CheckM2 completeness >=50% and contamination <=10%', f'{M}:36', '211', 'pass_qc')
add('qc_pass_wgs', 'isolate (WGS) genomes passing the screen', f'{M}:36; {R}:91', '124', 'pass_qc_wgs')
add('qc_pass_mag', 'MAGs passing the screen (medium- and high-quality MAGs)', f'{R}:54; {R}:91', '87', 'pass_qc_mag')
add('comp_wgs', 'mean CheckM2 completeness of isolates (%)', f'{R}:91; {S}:304', '99.97', 'mean_comp_wgs', tol=0.05)
add('comp_wgs_range', 'range of CheckM2 completeness of isolates (%)', f'{S}:306', ('99.01', '100.00'), mode='range', tol=0.2,
    orig=(VO.get('min_comp_wgs'), VO.get('max_comp_wgs')), rep=(VP['min_comp_wgs'], VP['max_comp_wgs']) if 'min_comp_wgs' in VP else None)
add('cont_wgs', 'mean CheckM2 contamination of isolates (%)', f'{S}:306', '0.41', 'mean_cont_wgs', tol=0.05)
add('comp_mag', 'mean completeness of MAGs (%)', f'{R}:91; {S}:328', '90.3', 'mean_comp_mag', tol=0.5,
    note='original column = provenance/evidence/checkm2-quality.tsv (CheckM2 1.1.0); the manuscript value matches Table S8 (90.25), which holds the CheckM2 1.0.2 screening values')
add('strict_mag', 'MAGs in the stricter marker category (completeness >90%, contamination <5%)', f'{M}:36', 'n.s.', 'strict_mag',
    note='count not stated in the manuscript; Table S8 labels 55 MAGs High and 32 Medium')
add('gunc5_comp', 'CheckM2 completeness range of the five GUNC-flagged isolates (%)', f'{M}:36', ('99.78', '100.00'), mode='range', tol=0.2,
    orig=VO.get('gunc5_comp_range'), rep=VP.get('gunc5_comp_range'))
add('gunc5_cont', 'CheckM2 contamination range of the five GUNC-flagged isolates (%)', f'{M}:36', ('0.00', '0.15'), mode='range', tol=0.1,
    orig=VO.get('gunc5_cont_range'), rep=VP.get('gunc5_cont_range'))
add('s16', 'genomes with a full-length 16S rRNA gene', f'{R}:91', '202', 's16', tol=2,
    orig=202, note='reproduced = barrnap 0.9 16S call not flagged partial; original = Table S8 16S presence (9 MAGs "No"; isolates counted as present)')
rows[-1]['original'] = '202'
add('checkm1_wgs', 'mean CheckM v1 completeness of isolates (%)', f'{R}:91; {S}:304', '99.4', notrun='CheckM v1 reference data not readable on IBEX (/ibex/reference/KSL/CheckM permission denied); not re-run')
add('evalg', 'mean BV-BRC EvalG fine consistency of isolates (%)', f'{R}:91; {S}:306', '98.1', notrun=NB)

# taxonomy
add('n_classes', 'GTDB classes spanned by the catalogue', f'{R}:91', '7', 'n_classes')
add('no_family', 'genomes without a family assignment', f'{R}:124', '0', 'no_family')
add('sp_un', 'genomes without a GTDB species assignment', f'{R}:124', '98', 'sp_unassigned')
add('sp_un_pct', 'genomes without a species assignment (%)', f'{R}:124', '46.4', 'sp_unassigned_pct')
add('g_un', 'genomes without a genus assignment', f'{R}:124', '5', 'genus_unassigned')
add('g_un_pct', 'genomes without a genus assignment (%)', f'{R}:124', '2.4', 'genus_unassigned_pct')
add('sp_un_mag', 'MAGs without a species assignment (%)', f'{R}:124; {S}:328', '72.4', 'sp_un_mag_pct')
add('sp_un_wgs', 'isolates without a species assignment (%)', f'{R}:124; {S}:304', '28.2', 'sp_un_wgs_pct')
add('sp_un_ga', 'share of Gamma- plus Alphaproteobacteria among species-unassigned genomes (%)', f'{R}:124', '63.3', 'sp_un_gamma_alpha_pct')
add('sp_un_59', 'Site 59 genomes without a species assignment (%)', f'{R}:124', '42.7', 'sp_un_S59_pct')
add('sp_un_60', 'Site 60 genomes without a species assignment (%)', f'{R}:124', '52.5', 'sp_un_S60_pct')
add('sp_as', 'genomes assigned to a named species by GTDB-Tk', f'{R}:128', '113', 'sp_assigned')
add('sp_as_pct', 'genomes assigned to a named species (%)', f'{R}:128', '53.6', 'sp_assigned_pct')
add('genera', 'named genera in the catalogue', f'{R}:132', '84', 'named_genera')
add('genera_1site', 'named genera restricted to one site', f'{R}:132', '79', 'genera_one_site')
add('genera_1site_pct', 'named genera restricted to one site (%)', f'{R}:132; {R}:165; {DI}:7; {A}:2 (94%)', '94.0', 'genera_one_site_pct')
for g, n in [('Salinivibrio', 12), ('Idiomarina', 10), ('Halomonas', 9), ('Vreelandella', 8), ('Marinobacter', 5)]:
    add(f'genus_{g}', f'Site 59 genomes of {g}', f'{M}:48; {R}:196', str(n), f'genus_S59_{g}')
add('MR59-10_class', 'GTDB class of MR59-10', f'{M}:46', 'Actinomycetes', 'MR59-10_class', mode='str')

# Table 3 / Table S10 (genomes and SGCs per class)
T3 = {'Gammaproteobacteria': (65, 18, 83, 33, 11, 13, 9), 'Bacilli': (50, 19, 69, 42, 37, 4, 1), 'Alphaproteobacteria': (4, 35, 39, 30, 0, 28, 2),
      'Bacteroidia': (8, 1, 9, 7, 1, 6, 0), 'Actinomycetes': (2, 5, 7, 6, 5, 1, 0), 'Bradymonadia': (1, 1, 2, 2, 0, 2, 0), 'Rhodothermia': (1, 1, 2, 2, 0, 2, 0)}
T3L = {'Gammaproteobacteria': 104, 'Bacilli': 105, 'Alphaproteobacteria': 106, 'Bacteroidia': 107, 'Actinomycetes': 108, 'Bradymonadia': 109, 'Rhodothermia': 110}
S10L = {c: l + 268 for c, l in T3L.items()}
for c, vals in T3.items():
    for v, col, lab in zip(vals, ['S59', 'S60', 'total'], ['Site 59 genomes', 'Site 60 genomes', 'genomes']):
        add(f'T3_{c}_{col}', f'Table 3: {lab} in {c}', f'{R}:{T3L[c]}; {S}:{S10L[c]}', str(v), f'cls_{c}_{col}')
    for v, col, lab in zip(vals[3:], ['total', 'WGS', 'MAG', 'both'], ['SGCs', 'WGS-only SGCs', 'MAG-only SGCs', 'WGS+MAG SGCs']):
        add(f'T3_{c}_sgc_{col}', f'Table 3: {lab} in {c} (class of the cluster representative)', f'{R}:{T3L[c]}; {S}:{S10L[c]}', str(v), f'sgc_{c}_{col}')

# clusters
add('sgc', 'species-level genome clusters (dRep 95% ANI, 30% AF)', f'{M}:38; {R}:126; {R}:112; {A}:2', '122', 'clusters')
add('sgc_wgs', 'SGCs with isolates only', f'{R}:126; {R}:112', '54', 'cl_wgs_only')
add('sgc_mag', 'SGCs with MAGs only', f'{R}:126; {R}:112', '56', 'cl_mag_only')
add('sgc_both', 'SGCs with isolates and MAGs', f'{R}:126; {R}:112', '12', 'cl_both')
for q, lab in [('cl_site_shared', 'SGCs with genomes from both sites'), ('cl_S59_only', 'SGCs with Site 59 genomes only'),
               ('cl_S60_only', 'SGCs with Site 60 genomes only'), ('cl_singletons', 'singleton SGCs')]:
    add(q, lab, 'not stated', 'n.s.', q)
add('gc_wgs', 'median GC of isolates (%)', f'{R}:126', '46.9', 'gc_med_wgs', tol=0.05,
    note='original analyze.py: 122 isolates (two assemblies missing from its path list), all 87 MAGs; reproduced: all 124 isolates')
add('gc_mag', 'median GC of "MAG-only assemblies" (%) as computed in the original (all 87 MAGs)', f'{R}:126', '59.6', 'gc_med_mag', tol=0.05)
add('gc_magonly', 'median GC of MAGs in MAG-only SGCs (%) (the text wording)', f'{R}:126', '59.6', 'gc_med_magonly', tol=0.05,
    note='the text says MAG-only assemblies; the archived computation used all MAGs')
add('gc_p', 'Mann-Whitney P, isolate vs MAG GC', f'{R}:126', '3.1e-7', 'gc_p_wgs_mag', mode='pexp', tol=0.3)

# Table S7 / S8 per class
S7 = {'Bacilli': (298, 45, 17, 62, '99.98', '4.39', 15), 'Gammaproteobacteria': (299, 43, 9, 52, '99.98', '3.64', 13), 'Actinomycetes': (300, 2, 4, 6, '99.83', '3.92', 3),
      'Alphaproteobacteria': (301, 0, 3, 3, '99.88', '4.74', 3), 'Bacteroidia': (302, 1, 0, 1, '100.00', '5.16', 1)}
S8 = {'Alphaproteobacteria': (320, 4, 32, 36, '87.9', '3.65', 26), 'Gammaproteobacteria': (321, 22, 9, 31, '93.4', '4.25', 20), 'Bacteroidia': (322, 7, 1, 8, '89.0', '3.78', 8),
      'Bacilli': (323, 5, 2, 7, '92.9', '4.33', 4), 'Bradymonadia': (324, 1, 1, 2, '77.7', '5.28', 2), 'Rhodothermia': (325, 1, 1, 2, '95.3', '4.59', 2), 'Actinomycetes': (326, 0, 1, 1, '85.6', '2.62', 1)}
for src, T, tag in [('WGS', S7, 'S7'), ('MAG', S8, 'S8')]:
    for c, (ln, a, b, n, comp, size, un) in T.items():
        loc = f'{S}:{ln}'
        add(f'{tag}_{c}_S59', f'Table {tag}: {src} {c} at Site 59', loc, str(a), f'{src}_{c}_S59')
        add(f'{tag}_{c}_S60', f'Table {tag}: {src} {c} at Site 60', loc, str(b), f'{src}_{c}_S60')
        add(f'{tag}_{c}_n', f'Table {tag}: {src} {c} total', loc, str(n), f'{src}_{c}_n')
        add(f'{tag}_{c}_comp', f'Table {tag}: mean completeness of {src} {c} (%)', loc, comp, f'{src}_{c}_meancomp', tol=0.5 if src == 'MAG' else 0.05)
        add(f'{tag}_{c}_size', f'Table {tag}: median size of {src} {c} (Mb)', loc, size, f'{src}_{c}_medsize', tol=0.01)
        add(f'{tag}_{c}_unsp', f'Table {tag}: {src} {c} without species assignment', loc, str(un), f'{src}_{c}_unsp')
add('S7_medsize', 'Table S7: median size of all isolates (Mb)', f'{S}:304', '4.20', 'WGS_medsize', tol=0.01)
add('S8_medsize', 'Table S8: median size of all MAGs (Mb)', f'{S}:328', '3.96', 'MAG_medsize', tol=0.01)

# traits (KOfam markers)
TR = [('umuC_tls', 'Translesion synthesis (umuC)', 179, '0.244', '0.000'), ('ectoine', 'Ectoine biosynthesis (ectC)', 180, '0.473', '0.225'),
      ('kdp_potassium', 'Kdp potassium uptake (kdpB)', 181, '0.053', '0.400'), ('taurine_dox', 'Taurine dioxygenase (K03119)', 183, '0.031', '0.037'),
      ('dsrAB', 'Dissimilatory sulfite reductase (dsrAB)', 184, '0.000', '0.013'), ('t4ss_conj', 'Conjugative T4SS (virB4/virD4)', 189, '0.023', '0.175'),
      ('nir_denit', 'Denitrification (nirK/nirS)', 190, '0.260', '0.200')]
for t, lab, ln, a, b in TR:
    add(f'T4_{t}_S59', f'Table 4 prevalence at Site 59: {lab}', f'{R}:{ln}', a, f'tr_{t}_S59_prev')
    add(f'T4_{t}_S60', f'Table 4 prevalence at Site 60: {lab}', f'{R}:{ln}', b, f'tr_{t}_S60_prev')
s12 = {r['trait']: r for r in tsv(ROOT / 'provenance/evidence/phylogenetic-tests.tsv')}
for t, lab, ln, a, b in TR:
    add(f'S12_{t}_npos', f'Table S12 positive genomes: {lab}', f'{S}:416 (Table S12 n_pos_primary)', s12[t]['n_pos'], f'tr_{t}_npos')
add('umuC_59', 'Site 59 genomes with KOfam umuC', f'{R}:154', '32', 'tr_umuC_tls_S59_n')
add('umuC_60', 'Site 60 genomes with KOfam umuC', f'{R}:154', '0', 'tr_umuC_tls_S60_n')
add('kdp_60pct', 'Site 60 genomes with KOfam kdpB (%)', f'{R}:154', '40.0', None, orig=100 * VO['tr_kdp_potassium_S60_prev'],
    rep=100 * VP['tr_kdp_potassium_S60_prev'] if 'tr_kdp_potassium_S60_prev' in VP else None)
add('kdp_59pct', 'Site 59 genomes with KOfam kdpB (%)', f'{R}:154', '5.3', None, orig=100 * VO['tr_kdp_potassium_S59_prev'],
    rep=100 * VP['tr_kdp_potassium_S59_prev'] if 'tr_kdp_potassium_S59_prev' in VP else None)
add('t4ss_60pct', 'Site 60 genomes with KOfam virB4/virD4 (%)', f'{R}:154', '17.5', None, orig=100 * VO['tr_t4ss_conj_S60_prev'],
    rep=100 * VP['tr_t4ss_conj_S60_prev'] if 'tr_t4ss_conj_S60_prev' in VP else None)
add('t4ss_59pct', 'Site 59 genomes with KOfam virB4/virD4 (%)', f'{R}:154', '2.3', None, orig=100 * VO['tr_t4ss_conj_S59_prev'],
    rep=100 * VP['tr_t4ss_conj_S59_prev'] if 'tr_t4ss_conj_S59_prev' in VP else None)
add('t4ss_60n', 'Site 60 genomes with virB4/virD4', f'{RD}:2', '14', 'tr_t4ss_conj_S60_n')
add('t4ss_genera', 'genera of the Site 60 virB4/virD4 genomes', f'{RD}:2', ['Allorhizobium', 'Devosia', 'Erythrobacter', 'Pannonibacter', 'Sphingomonas'],
    't4ss_S60_genera', mode='set', note='text lists Allorhizobium, Pannonibacter, Devosia, Erythrobacter and Sphingomonas')
add('dsr_one', 'genomes with dsrAB (one positive genome)', f'{M}:46; {R}:170', '1', 'tr_dsrAB_npos')
add('kup_59', 'Site 59 genomes with at least one K+ uptake system (Trk/Ktr/Kdp/Kup KOfam)', f'{R}:154', '131', 'S59_Kuptake')
add('saltout_59', 'Site 59 genomes with de novo compatible-solute synthesis (%; ectoine or betaine KOfam)', f'{R}:154', '84', 'S59_saltout_pct')
add('ect_gamma', 'ectoine biosynthesis in Gammaproteobacteria, Site 59 vs 60 (%)', f'{R}:154', '71 / 6', notrun=NB + f'; KOfam ectC proxy: original {VO.get("ect_gamma_S59_pct", 0):.0f}/{VO.get("ect_gamma_S60_pct", 0):.0f}, re-run {VP.get("ect_gamma_S59_pct", float("nan")):.0f}/{VP.get("ect_gamma_S60_pct", float("nan")):.0f}')
add('envz', 'EnvZ/OmpR regulon in Gammaproteobacteria, Site 60 vs 59 (%)', f'{R}:154', '94 / 42', notrun=NB)
add('denit_gamma', 'denitrification in Site 59 vs 60 Gammaproteobacteria (%)', f'{R}:202', '48 / 6', notrun=NB + f'; KOfam nirK/nirS proxy: original {VO.get("nir_gamma_S59_pct", 0):.0f}/{VO.get("nir_gamma_S60_pct", 0):.0f}, re-run {VP.get("nir_gamma_S59_pct", float("nan")):.0f}/{VP.get("nir_gamma_S60_pct", float("nan")):.0f}')
add('cys', 'cysteine biosynthesis subsystem, Site 59 / 60 (%)', f'{R}:211', '82.4 / 83.8', notrun=NB)
add('taurine_bvbrc', 'taurine and alkanesulfonate catabolism subsystem at Site 59 (%)', f'{R}:211', '30.5', notrun=NB)
sox = None
if 'markers' in HAVE:
    sox = (sum(P[k]['markers']['soxABXYZ_complete_kofam'] == '1' for k in KEYS if SITE[k] == 'S60'),
           sum(P[k]['markers']['soxABXYZ_complete_kofam'] == '1' for k in KEYS if SITE[k] == 'S59'))
add('sox_bvbrc', 'complete Sox subsystem, Site 60 / Site 59 genomes', f'{R}:213', '16 / 0', notrun=NB + (f'; KOfam soxABXYZ-complete proxy (re-run): {sox[0]} / {sox[1]}' if sox else ''))
add('sload_59', 'mean sulfur-cycle marker load, Site 59', f'{R}:213', '0.92', 'Sload_S59')
add('sload_60', 'mean sulfur-cycle marker load, Site 60', f'{R}:213', '2.75', 'Sload_S60')
add('sload_p', 'Mann-Whitney P of sulfur marker load between sites', f'{R}:213', '1.1e-8', 'Sload_p', mode='pexp', tol=0.3)
add('sload_g59', 'mean sulfur marker load, Site 59 Gammaproteobacteria', f'{R}:213', '0.51', 'Sload_gamma_S59')
add('sload_g60', 'mean sulfur marker load, Site 60 Gammaproteobacteria', f'{R}:213', '2.50', 'Sload_gamma_S60')
add('sload_b59', 'mean sulfur marker load, Site 59 Bacilli', f'{R}:213', '1.41', 'Sload_bacilli_S59')
add('sload_b60', 'mean sulfur marker load, Site 60 Bacilli', f'{R}:213', '1.58', 'Sload_bacilli_S60')
add('oxy', 'genomes with oxygenic photosystem genes (psbA-D, psaA/B)', f'{R}:217', '0', 'oxygenic')
add('anoxy', 'genomes with anoxygenic reaction-centre genes (pufL/pufM)', f'{R}:217', '10', 'anoxygenic')
add('pf_g', 'genomes with a PF02788 RuBisCO large-chain domain', f'{R}:217', '16', 'pf_genomes',
    note='original = geNomad gene annotation (04_plasmid_hgt/rubisco_contig_class.tsv); re-run = hmmsearch --cut_ga PF02788 on Prodigal proteins')
add('pf_c', 'PF02788 gene copies', f'{R}:217; Fig. 9c', '18', 'pf_copies')
add('pf_59', 'Site 59 genomes with PF02788', f'{R}:217', '5', 'pf_S59')
add('pf_60', 'Site 60 genomes with PF02788', f'{R}:217', '11', 'pf_S60')
add('pf_59set', 'the Site 59 PF02788 genomes', f'{R}:217', ['EQ59_MAG29', 'EQ59_MAG32', 'EQ59_MAG40', 'MR59-84', 'MR59-85'], 'pf_S59_set', mode='set')
if 'markers' in HAVE:
    six = ['MR60-2', 'MR60-28', 'EQ60_MAG03', 'EQ60_MAG40', 'EQ60_MAG24', 'EQ60_MAG26']
    co = [g for g in six if P[KEY_OF[g]]['markers']['PF02788_and_prk_K00855_kofam'] == '1']
    add('cbb6_prk', 'of the six CBB genomes, those co-encoding PF02788 RuBisCO and KOfam phosphoribulokinase (K00855)', f'{R}:217', '6', None,
        orig=0, rep=len(co), note='original KOfam targeted scan found prkB in 0 genomes (SUMMARY.md, "detection failure"); manuscript claim rests on the metabolic models; re-run genomes: ' + ','.join(co))
    nif = [g for g in ['EQ60_MAG27', 'EQ60_MAG28'] if P[KEY_OF[g]]['markers']['nifHDK_kofam'] == '1' and P[KEY_OF[g]]['markers']['nifENX_kofam'] == '1']
    add('nif_hydrogenophaga', 'Hydrogenophaga MAGs EQ60_MAG27/28 encoding nifHDK with nifENX (KOfam)', f'{R}:226', '2', None, orig=None, rep=len(nif))
    # break the PF02788 genomes down by KOfam: RuBisCO proper (K01601) vs RuBisCO-like MtnW (K08965)
    kcf = defaultdict(set)
    if (RES / 'ko_counts.tsv.gz').exists():
        for r in tsv(RES / 'ko_counts.tsv.gz'):
            kcf[r['catalog_key']].add(r['KO'])
    pfk = [k for k in KEYS if P[k].get('pf02788', 0) > 0]
    add('pf_rbcL', 'PF02788 genomes that also carry KOfam RuBisCO large chain K01601 (Form I/II)', f'{R}:217', 'n.s.', None,
        rep=sum('K01601' in kcf[k] for k in pfk), note='genomes: ' + ','.join(sorted(GID[k] for k in pfk if 'K01601' in kcf[k])))
    add('pf_mtnW', 'PF02788 genomes that carry KOfam RuBisCO-like protein MtnW K08965 (Form IV)', f'{R}:217', 'n.s.', None,
        rep=sum('K08965' in kcf[k] for k in pfk))
    s60r = sorted(GID[k] for k in pfk if 'K01601' in kcf[k] and SITE[k] == 'S60')
    add('rbcL_S60_set', 'Site 60 genomes with KOfam K01601 among PF02788 genomes vs the six CBB genomes named in the text', f'{R}:217',
        sorted(six), None, mode='set', rep=s60r, note='text: six CBB-competent genomes (from the metabolic models)')
add('hpem', 'HPEM-7 vs HPEM-15 metagenome copy densities', f'{R}:156', '2.64 vs 1.40 etc.', notrun='metagenomic assemblies of the enrichments are not in the package (only the 211 genomes)')
add('excluded18', '18 isolate assemblies excluded by 16S identity / co-binning', f'{M}:36', '18', notrun='excluded assemblies not in the package')

# ---------------------------------------------------------------- per-genome agreement
def agree(qid, label, pairs, floor=None, note=''):
    pairs = list(pairs)
    n = len(pairs); a = sum(x == y for x, y in pairs)
    r = dict(id=qid, quantity='per-genome agreement: ' + label, location='per-genome', manuscript='', original=str(n),
             reproduced=f'{a}/{n} ({100 * a / n:.1f}%)' if n else 'NA', status='agreement', tolerance='' if floor is None else f'floor {floor}', note=note)
    if floor is not None and n and a / n < floor:
        r['status'] = 'agreement below floor'
    rows.append(r)


def near(a, b, t):
    return a is not None and b is not None and abs(a - b) <= t


import openpyxl  # noqa: E402
wb = openpyxl.load_workbook(ROOT / 'Supplementary_Tables_S1_to_S15.xlsx', read_only=True, data_only=True)
s7 = {r[3]: r for r in list(wb['Table S7'].iter_rows(values_only=True))[3:127] if r[1]}
s8 = {r[2]: r for r in list(wb['Table S8'].iter_rows(values_only=True))[3:90] if r[1]}


def s7row(k):
    return s7.get(k) or s7.get(k + '_metaflye') or s7.get(k.replace('_bin2_metaflye', '_bin2-metaflye'))


st_rows = {r['catalog_key']: r for r in tsv(RES / 'genome_stats.tsv')}
sup = []
for k in KEYS:
    if SRC[k] == 'WGS':
        r = s7row(k)
        if r:
            sup.append((k, int(r[14]), int(r[15]), int(r[17]), float(r[16])))
    else:
        r = s8.get(k)
        if r:
            sup.append((k, int(r[10]), int(r[9]), int(r[11]), 100 * float(r[12])))
agree('stat_contigs_S7S8', 'contig count = Table S7/S8', ((x[1], int(st_rows[x[0]]['contigs'])) for x in sup), 0.99, f'{len(sup)} genomes matched to a Table S7/S8 row')
agree('stat_len_S7S8', 'total length = Table S7/S8', ((x[2], int(st_rows[x[0]]['total_length'])) for x in sup), 0.99)
agree('stat_n50_S7S8', 'N50 = Table S7/S8', ((x[3], int(st_rows[x[0]]['N50'])) for x in sup), 0.99)
agree('stat_gc_S7S8', 'GC within 0.01 (S7) / 0.5 (S8, two decimals of a fraction) percentage points of Table S7/S8',
      ((True, near(x[4], float(st_rows[x[0]]['gc_all']), 0.01 if SRC[x[0]] == 'WGS' else 0.5)) for x in sup), 0.99)
ss = {r['catalog_key']: r for r in tsv(ROOT / 'analyses-ibex/10_comment_analyses/seqstats.tsv')}
agree('stat_seqkit', 'contigs, length, N50 and GC (2 dp) = original seqkit table (10_comment_analyses/seqstats.tsv)',
      ((True, (int(ss[k]['num_seqs']), int(ss[k]['sum_len']), int(ss[k]['N50']), ss[k]['GC']) ==
        (int(st_rows[k]['contigs']), int(st_rows[k]['total_length']), int(st_rows[k]['N50']), f"{float(st_rows[k]['gc_all']):.2f}")) for k in KEYS if k in ss), 0.99,
      'seqkit table covers 209 of 211 genomes')
if 'checkm2' in HAVE:
    both = [k for k in KEYS if 'comp' in O[k] and 'comp' in P[k]]
    agree('checkm2_comp_exact', 'CheckM2 completeness identical to original', ((O[k]['comp'], P[k]['comp']) for k in both))
    agree('checkm2_comp_0.5', 'CheckM2 completeness within 0.5 points of original', ((True, near(O[k]['comp'], P[k]['comp'], 0.5)) for k in both), 0.95)
    agree('checkm2_cont_0.5', 'CheckM2 contamination within 0.5 points of original', ((True, near(O[k]['cont'], P[k]['cont'], 0.5)) for k in both), 0.95)
    tier = lambda d: 'high' if d['comp'] > 90 and d['cont'] < 5 else ('medium' if d['comp'] >= 50 and d['cont'] <= 10 else 'low')
    agree('tier', 'quality tier (>90/<5, >=50/<=10) same as with original CheckM2 values', ((tier(O[k]), tier(P[k])) for k in both), 0.97)
    s8t = {'High': 'high', 'Medium': 'medium', 'Low': 'low'}
    agree('tier_S8', 'MAG quality tier same as Table S8 label', ((s8t[s8[k][7]], tier(P[k])) for k in KEYS if SRC[k] == 'MAG' and k in s8), None,
          'Table S8 labels come from the CheckM2 1.0.2 screening values')
if 'gtdbtk' in HAVE:
    agree('tax_full', 'GTDB-Tk classification string identical to original', ((O[k]['tax'], P[k]['tax']) for k in KEYS), 0.95)
    for rk, nm in [('c', 'class'), ('g', 'genus'), ('s', 'species')]:
        agree(f'tax_{rk}', f'GTDB {nm} identical to original', ((rank(O[k]['tax'], rk), rank(P[k]['tax'], rk)) for k in KEYS), 0.95)
if 'drep' in HAVE:
    pairs = [(a, b) for i, a in enumerate(KEYS) for b in KEYS[i + 1:]]
    agree('clu_pairs', 'genome pairs with the same co-clustering state as the original dRep run',
          (((O[a]['cluster'] == O[b]['cluster']), (P[a]['cluster'] == P[b]['cluster'])) for a, b in pairs), 0.999)
    oc = defaultdict(set); pc = defaultdict(set)
    for k in KEYS:
        oc[O[k]['cluster']].add(k); pc[P[k]['cluster']].add(k)
    oset = {frozenset(v) for v in oc.values()}; pset = {frozenset(v) for v in pc.values()}
    rows.append(dict(id='clu_identical', quantity='per-genome agreement: clusters with identical membership', location='per-genome', manuscript='',
                     original=str(len(oset)), reproduced=f'{len(oset & pset)}/{len(oset)}', status='agreement', tolerance='', note=''))
    agree('clu_rep', 'cluster representative identical (genomes that are representatives in either run)',
          ((bool(O[k].get('rep')), bool(P[k].get('rep'))) for k in KEYS if O[k].get('rep') or P[k].get('rep')))
if 'genes' in HAVE:
    gs = {k: P[k]['genes'] for k in KEYS}
    agree('prodigal', 'Prodigal gene coordinates identical to the analysed protein set (data/proteins)', ((True, gs[k]['identical_gene_coordinates'] == '1') for k in KEYS), 0.99)
    agree('s16_mag', 'MAG 16S presence (barrnap full-length) = Table S8 16S presence', ((s8[k][4] == 'Yes', P[k]['s16_full']) for k in KEYS if SRC[k] == 'MAG'), None)
if 'markers' in HAVE:
    kos = sorted(THR)
    agree('ko_calls', 'targeted KO presence calls (47 KOs x 211 genomes) identical to original', ((ko in O[k]['kos'], ko in P[k]['kos']) for k in KEYS for ko in kos), 0.99,
          'MR59-10 has no original new_hits rows (umuC/umuD/nirK/nirS/virB4/virD4 never scanned) and its original target scan used the MR59-10 protein file')
    th = tsv(RES / 'target_hits.tsv'); ps = {}
    for r in th:
        ko = r['query']
        if ko in THR:
            ps[(r['catalog_key'], ko)] = float(r['full_score']) if STY[ko] == 'full' else float(r['best_dom_score'])
    common = set(ps) & set(OSCORE)
    agree('ko_scores', 'targeted KO best scores identical to original (genome-KO pairs scored in both)', ((OSCORE[x], ps[x]) for x in common), None)
    for t, lab, *_ in TR:
        agree(f'trait_{t}', f'trait {t} call identical to original trait_table.tsv', ((O[k]['traits'][t], P[k]['traits'][t]) for k in KEYS), 0.98)
    if all('markers' in P[k] and P[k]['markers'].get('kofam_full_umuC_K03502', 'NA') != 'NA' for k in KEYS):
        agree('kofamscan_vs_hmm', 'full KofamScan call = targeted hmmsearch call (same proteins, 47 KOs)',
              ((ko in P[k]['kos'], P[k]['markers'][[c for c in P[k]['markers'] if c.startswith('kofam_full_') and c.endswith(ko)][0]] == '1') for k in KEYS for ko in kos), 0.99)
    agree('pf_set', 'PF02788 presence per genome = original geNomad-based RuBisCO list', ((O[k]['pf02788'] > 0, P[k]['pf02788'] > 0) for k in KEYS), 0.99)

# ---------------------------------------------------------------- write and check
cols = ['id', 'quantity', 'location', 'manuscript', 'original', 'reproduced', 'status', 'tolerance', 'original_vs_manuscript', 'note']
for r in rows:
    if isinstance(r['manuscript'], (list, tuple)):
        r['manuscript'] = fmt(list(r['manuscript']) if r['id'].endswith(('set', 'genera')) else '–'.join(r['manuscript']))
with open(args.out, 'w') as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)
exp = {}
if args.expected.exists():
    for r in tsv(args.expected):
        exp[r['id']] = r
bad = [r for r in rows if r['status'] in ('differs', 'agreement below floor') and r['id'] not in exp]
gone = [i for i in exp if not any(r['id'] == i and r['status'] in ('differs', 'agreement below floor') for r in rows)]
cnt = Counter(r['status'].split(' (')[0] for r in rows)
print('rows:', len(rows), dict(cnt))
for i in gone:
    print('note: expected difference no longer present:', i)
for r in bad:
    print('UNEXPECTED', r['id'], r['quantity'], 'manuscript', r['manuscript'], 'reproduced', r['reproduced'])
sys.exit(1 if bad else 0)
