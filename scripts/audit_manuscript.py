#!/usr/bin/env python3
"""Recount manuscript values from the archived evidence tables; check conversion integrity."""
from pathlib import Path
import csv, collections, hashlib, json, math, re, zipfile

ROOT = Path(__file__).resolve().parent.parent
E = ROOT / 'provenance/evidence'


def rows(name, delimiter='\t'):
    with (E / name).open(newline='') as f:
        return list(csv.DictReader(f, delimiter=delimiter))


m = rows('genome-metadata.tsv')
assert len(m) == 211
counts = {}
for source in ['all', 'WGS', 'MAG']:
    rr = m if source == 'all' else [r for r in m if r['genome type'] == source]
    n = sum(r['GTDB classification'].split(';')[-1] == 's__' for r in rr)
    counts[source] = {'genomes': len(rr), 'species_unassigned': n, 'percentage': 100 * n / len(rr)}
assert [(counts[x]['genomes'], counts[x]['species_unassigned']) for x in counts] == [(211, 98), (124, 35), (87, 63)]

genera = collections.defaultdict(set)
for r in m:
    genus = next(x[3:] for x in r['GTDB classification'].split(';') if x.startswith('g__'))
    if genus:
        genera[genus].add(r['sample origin'].split('-')[0])
assert len(genera) == 84 and sum(len(s) == 1 for s in genera.values()) == 79

# Genome-level fastANI vs GTDB R226 species representatives (210 evaluated genomes, MR59-10 omitted)
with (ROOT / 'analyses-ibex/07_endemicity/results/endemicity_per_genome_fastani.tsv').open() as f:
    en = list(csv.DictReader(f, delimiter='\t'))
assert len(en) == 210


def _cls(r):
    a = None if r['best_ani'] == 'NA' else float(r['best_ani'])
    af = 0 if r['best_af_query'] == 'NA' else float(r['best_af_query'])
    return 'unmatched' if a is None or a < 80 else ('cosmopolitan' if a >= 95 and af >= 30 else 'regional')


assert all(_cls(r) == r['endemicity'] for r in en)
ec = collections.Counter(r['endemicity'] for r in en)
assert (ec['cosmopolitan'], ec['regional'], ec['unmatched']) == (122, 64, 24)
assert 210 - ec['cosmopolitan'] == 88
for _site, _n, _k in [('S60', 80, 44), ('S59', 130, 44)]:
    ss = [r for r in en if r['site'] == _site]
    assert len(ss) == _n and sum(r['endemicity'] != 'cosmopolitan' for r in ss) == _k

# Dereplicated 122 SGCs and cleaned habitat assignments (saltcrust_soil merged into S59 soil; MR60-7 in S60 biofilm)
cw = {r['catalog_key']: r for r in rows('crosswalk.tsv')}
c = rows('drep-clusters.csv', ',')
w = rows('drep-representatives.csv', ',')
assert len(c) == 211 and len({r['genome'] for r in c}) == 211
clusters = collections.defaultdict(list)
for r in c:
    clusters[r['secondary_cluster']].append(cw[r['genome'].removesuffix('.fa')])
assert len(clusters) == len(w) == 122
provenance = collections.Counter('+'.join(sorted({x['source'] for x in rr})) for rr in clusters.values())
assert provenance == {'WGS': 54, 'MAG': 56, 'MAG+WGS': 12}
winners = {r['cluster']: cw[r['genome'].removesuffix('.fa')] for r in w}
metadata = {r['GenomeID']: r for r in m}
classes = collections.Counter(
    next(v[3:] for v in metadata[r['genome']]['GTDB classification'].split(';') if v.startswith('c__'))
    for r in winners.values()
)
assert classes['Bacilli'] == 42 and classes['Actinomycetes'] == 6
assert cw['37_MR59-10_bin1']['class'] == 'Bacilli'  # known stale crosswalk class; GTDB taxonomy above governs

habitats = {}
for site, hab in [
    ('S59', 'sediment'),
    ('S59', 'soil'),
    ('S59', 'surfacewater'),
    ('S60', 'biofilm'),
    ('S60', 'sediment'),
    ('S60', 'surfacewater'),
]:
    keys = [k for k, r in winners.items() if r['site'] == site and r['microhabitat'] == hab]
    habitats[site + '_' + hab] = {
        'clusters': len(keys),
        'sources': dict(collections.Counter('+'.join(sorted({r['source'] for r in clusters[k]})) for k in keys)),
    }
assert [habitats[k]['clusters'] for k in ['S59_sediment', 'S59_soil', 'S59_surfacewater', 'S60_biofilm', 'S60_sediment', 'S60_surfacewater']] == [35, 27, 9, 30, 17, 4]

# Seeded phylogenetic regression (12 planned traits, 11 finite tests, BH q = 0.144 for t4ss_conj)
with (ROOT / 'provenance/review-loop/05-revision-round2/reproduction/diagnostic-tests.tsv').open(newline='') as f:
    tests = list(csv.DictReader(f, delimiter='\t'))
p = sorted((float(r['p']), r['trait']) for r in tests if r['p'] != 'NA')
assert len(tests) == 12 and len(p) == 11
q = {}
minimum = 1.0
for i in range(len(p) - 1, -1, -1):
    minimum = min(minimum, p[i][0] * len(p) / (i + 1))
    q[p[i][1]] = minimum
assert math.isclose(q['t4ss_conj'], 0.1443599, rel_tol=1e-4), q['t4ss_conj']
t4_row = next(r for r in tests if r['trait'] == 't4ss_conj')
assert math.isclose(float(t4_row['q_finite']), q['t4ss_conj'], rel_tol=1e-6)

# GCF summary from reproduction/E_bgc (present in the reproducibility package)
gcf_sum = None
gcf_path = ROOT / 'reproduction/E_bgc/results/gcf_summary.tsv'
if (ROOT / 'reproduction').exists() or gcf_path.exists():
    with gcf_path.open() as f:
        gcf_sum = {r['quantity']: int(r['n']) for r in csv.DictReader(f, delimiter='\t')}
    assert gcf_sum['GCFs'] == 768 and gcf_sum['site-restricted GCFs'] == 708

# Salinity contrast outputs (n=5 vs n=7 MAGs from 59-MR-SR1)
with (ROOT / 'analyses-ibex/02_salinity/osmo_per_category.tsv').open() as f:
    osmo = {r['category']: (float(r['mean_copies_per_Mbp_150']), float(r['mean_copies_per_Mbp_70'])) for r in csv.DictReader(f, delimiter='\t')}
assert math.isclose(osmo['gb_proline_abc'][0], 2.6428, abs_tol=1e-3) and math.isclose(osmo['gb_proline_abc'][1], 1.3969, abs_tol=1e-3)
assert math.isclose(osmo['ectoine_biosynth'][0], 0.7968, abs_tol=1e-3) and math.isclose(osmo['ectoine_biosynth'][1], 0.6603, abs_tol=1e-3)

# BV-BRC Jaccard PERMANOVA reproduced from Table S10
with (ROOT / 'analyses-ibex/10_comment_analyses/bvbrc_permanova.tsv').open() as f:
    bvbrc = {r['term']: r for r in csv.DictReader(f, delimiter='\t')}
assert round(float(bvbrc['habitat']['R2']), 3) == 0.096 and float(bvbrc['habitat']['p_value']) == 0.001
assert round(float(bvbrc['site_norm']['R2']), 3) == 0.025 and float(bvbrc['site_norm']['p_value']) == 0.001

# Figure extraction is byte-for-byte. If the untracked source is absent, hashes still verify the extracted artifacts.
manifest = json.loads((ROOT / 'provenance/figure-manifest.json').read_text())
expected = ['scheme:1', 'fig:1', 'fig:S1', 'fig:S2', 'fig:S3', 'fig:2', 'fig:3', 'fig:4', 'fig:S5', 'fig:S6', 'fig:5', 'fig:6', 'fig:S7', 'fig:7', 'fig:8']
assert [r['label'] for r in manifest] == expected
source = ROOT / 'source/EQ-aquatic-draft-V18-newanalyses-tracked.docx'
z = zipfile.ZipFile(source) if source.exists() else None
for r in manifest:
    data = (ROOT / r['file']).read_bytes()
    assert hashlib.sha256(data).hexdigest() == r['sha256']
    if z:
        assert data == z.read('word/media/' + Path(r['file']).name)

main_tex_files = [
    ROOT / 'main.tex',
    ROOT / 'sections/00_abstract.tex',
    ROOT / 'sections/01_introduction.tex',
    ROOT / 'sections/02_methods.tex',
    ROOT / 'sections/03_results.tex',
    ROOT / 'sections/04_discussion.tex',
    ROOT / 'sections/06_data_availability.tex',
    ROOT / 'sections/07_code_availability.tex',
    ROOT / 'sections/08_contributions.tex',
    ROOT / 'sections/09_funding.tex',
    ROOT / 'sections/10_competing_interests.tex',
    ROOT / 'sections/11_acknowledgments.tex',
]
supp_tex_files = [
    ROOT / 'supplement.tex',
    ROOT / 'sections/supplement.tex',
    ROOT / 'sections/replicon-details.tex',
]
main_tex = '\n'.join(p.read_text() for p in main_tex_files)
tex = main_tex + '\n' + '\n'.join(p.read_text() for p in supp_tex_files)
assert '—' not in tex and '---' not in tex
assert '{[}' not in tex
# Legacy '60-MR-MD2' must never appear in main text (permitted only in Table S14 legacy-label crosswalk)
assert '60-MR-MD2' not in main_tex
assert 'GCA_991053835' not in tex and 'ERZ30438661' not in tex and 'ERZ29433199' not in tex

bib = (ROOT / 'references.bib').read_text()
keys = set(re.findall(r'@\w+\{([^,]+),', bib))
cited = set(k.strip() for s in re.findall(r'\\cite\w*\{([^}]+)\}', tex) for k in s.split(','))
assert cited <= keys, (cited - keys)
assert {'ref' + str(i) for i in range(1, 75)} <= keys
labels = set(re.findall(r'\\label\{([^}]+)\}', tex))
references = {k.removeprefix('M-') for k in re.findall(r'\\ref\{([^}]+)\}', tex)}
assert references <= labels, references - labels

rakpr_cw = rows('rakpr-isolate-crosswalk.tsv')
assert len(rakpr_cw) == 124
in_rakpr = [r for r in rakpr_cw if r['rakpr_quality_tier'] in ('HQ', 'MQ')]
assert len(in_rakpr) == 109
assert all(r['rakpr_drep171_cluster'] != 'NA' for r in in_rakpr)
rakpr_clusters = {c for r in in_rakpr for c in r['rakpr_drep171_cluster'].split(',')}
assert len(rakpr_clusters) == 66

xlsx_path = ROOT / 'Supplementary_Tables_S1_to_S15.xlsx'
assert xlsx_path.exists()
for log_name in ['main.log', 'supplement.log']:
    log = ROOT / log_name
    if log.exists():
        content = log.read_text()
        assert not re.search(r'undefined|multiply defined|Fatal error|^!', content, re.M), f'Error in {log_name}'

# Fig. 6c / Results: genus gene presence by KOfam assignment (Site 59 genera)
with (ROOT / 'analyses-ibex/05_strain_pangenome/genus_gene_presence_kofam.tsv').open() as f:
    gp = {(r['genus'], r['gene']): (int(r['n_present']), int(r['n_total'])) for r in csv.DictReader(f, delimiter='\t')}
assert {g: gp[(g, 'recA')][1] for g in ['Salinivibrio', 'Idiomarina', 'Halomonas', 'Vreelandella', 'Marinobacter']} == {
    'Salinivibrio': 12, 'Idiomarina': 10, 'Halomonas': 9, 'Vreelandella': 8, 'Marinobacter': 5
}
full = lambda g, gs: all(gp[(g, x)][0] == gp[(g, x)][1] for x in gs)
none = lambda g, gs: all(gp[(g, x)][0] == 0 for x in gs)
for g in ['Halomonas', 'Vreelandella']:
    assert full(g, ['umuC', 'umuD', 'ectA', 'ectB', 'ectC'])
for g in ['Salinivibrio', 'Idiomarina', 'Marinobacter']:
    assert none(g, ['umuC', 'umuD']) and full(g, ['imuA', 'imuB', 'dnaE2'])
assert [gp[('Salinivibrio', x)] for x in ['ectA', 'ectB', 'ectC']] == [(12, 12)] * 3
assert [gp[('Marinobacter', x)][0] for x in ['ectA', 'ectB', 'ectC']] == [5, 5, 4]
assert none('Idiomarina', ['ectA', 'ectB', 'ectC'])

report = {
    'species_assignment': counts,
    'genera': {'total': 84, 'one_site': 79},
    'species_clusters': 122,
    'cluster_provenance': dict(provenance),
    'representative_classes_from_taxonomy': dict(classes),
    'representative_habitats': habitats,
    'phylogenetic_tests': {
        'planned': 12,
        'finite': 11,
        't4ss_nominal_p': float(t4_row['p']),
        'BH_eleven_finite': q['t4ss_conj'],
        'BH_twelve_planned_sensitivity': float(t4_row['q_planned']),
    },
    'GCF_one_site_fraction': (gcf_sum['site-restricted GCFs'] / gcf_sum['GCFs']) if gcf_sum else None,
    'bvbrc_permanova': {
        'habitat_R2': float(bvbrc['habitat']['R2']),
        'habitat_p': float(bvbrc['habitat']['p_value']),
        'site_R2': float(bvbrc['site_norm']['R2']),
        'site_p': float(bvbrc['site_norm']['p_value']),
    },
    'rakpr_crosswalk': {'total_wgs': len(rakpr_cw), 'in_rakpr_hq_mq': len(in_rakpr), 'rakpr_sc_clusters': len(rakpr_clusters)},
    'figure_order': expected,
    'bibtex_entries': len(keys),
    'validation': 'All assertions passed',
}
(ROOT / 'provenance/audit-results.json').write_text(json.dumps(report, indent=2) + '\n')
print(json.dumps(report, indent=2))
