#!/usr/bin/env python3
"""Concordance of the aquatic catalogue with the Rub' al-Khali Pangenome Reference.

RAK-PR is the reference record for samples, cultures, sequencing runs, genome
identifiers and species clusters. The aquatic study analysed Flye assemblies of
the isolate read sets; RAK-PR deposits hifiasm assemblies of the same read sets.
This script compares the two for every isolate present in both and writes
provenance/rakpr-concordance.json and provenance/rakpr-concordance.tsv.

Inputs (all in this repository):
  provenance/evidence/rakpr-isolate-crosswalk.tsv  aquatic isolate to RAK-PR record
  provenance/evidence/genome-metadata.tsv          aquatic taxonomy
  analyses-ibex/12_phylo_trait/trait_table.tsv     aquatic trait calls
  data/rakpr/genomes.tsv                           RAK-PR deposit table (snapshot)
  data/rakpr/assembly_comparison.tsv               contig sets of both assemblies
  data/rakpr/rakpr_eggnog_marker_kos.tsv           marker KOs in RAK-PR eggNOG annotation
"""
import csv, json, collections
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
def tsv(p): return list(csv.DictReader(open(ROOT / p), delimiter='\t'))
def rank(t, r): return [x for x in t.split(';') if x.startswith(r + '__')][0]

xw = tsv('provenance/evidence/rakpr-isolate-crosswalk.tsv')
rak = {r['genome_id']: r for r in tsv('data/rakpr/genomes.tsv')}
meta = {r['GenomeID']: r for r in tsv('provenance/evidence/genome-metadata.tsv')}
traits = {r['catalog_key']: r for r in tsv('analyses-ibex/12_phylo_trait/trait_table.tsv')}
cmp_ = {r['aquatic_key']: r for r in tsv('data/rakpr/assembly_comparison.tsv')}
kos = {r['rakpr_genome_id']: r for r in tsv('data/rakpr/rakpr_eggnog_marker_kos.tsv')}

TRAIT_KOS = {'ectoine': ['K06720'], 'kdp_potassium': ['K01547'], 'dsrAB': ['K11180', 'K11181'],
             'taurine_dox': ['K03119'], 'umuC_tls': ['K03502'], 't4ss_conj': ['K03199', 'K03205'],
             'nir_denit': ['K00368', 'K15864']}

shared = [r for r in xw if r['rakpr_genome_id'] in rak]
rows, a2r, r2a = [], collections.defaultdict(set), collections.defaultdict(set)
agree = {t: [0, 0, 0, 0] for t in TRAIT_KOS}
for r in shared:
    q, c = rak[r['rakpr_genome_id']], cmp_[r['aquatic_catalog_key']]
    ta, tb = meta[r['aquatic_genome_id']]['GTDB classification'], q['gtdb_taxonomy']
    a2r[r['aquatic_drep122_cluster']].add(q['drep_species_cluster'])
    r2a[q['drep_species_cluster']].add(r['aquatic_drep122_cluster'])
    row = {'aquatic_genome_id': r['aquatic_genome_id'], 'rakpr_genome_id': r['rakpr_genome_id'],
           'ena_run': r['ena_run'], 'aquatic_flye_bp': c['aq_bp'], 'aquatic_flye_contigs': c['aq_n'],
           'rakpr_bp': c['rak_bp'], 'rakpr_contigs': c['rak_n'], 'identical_contig_set': c['identical_contig_set'],
           'aquatic_checkm2_completeness': r['aquatic_flye_checkm2_comp'], 'rakpr_checkm2_completeness': q['checkm2_completeness'],
           'aquatic_checkm2_contamination': r['aquatic_flye_checkm2_cont'], 'rakpr_checkm2_contamination': q['checkm2_contamination'],
           'genus_agrees': rank(ta, 'g') == rank(tb, 'g'), 'species_agrees': rank(ta, 's') == rank(tb, 's'),
           'aquatic_cluster': r['aquatic_drep122_cluster'], 'rakpr_cluster': q['drep_species_cluster']}
    k = kos[r['rakpr_genome_id']]
    for t, ks in TRAIT_KOS.items():
        x, y = int(traits[r['aquatic_catalog_key']][t]), int(any(int(k[i]) > 0 for i in ks))
        agree[t][2 * x + y] += 1
        row[f'{t}_aquatic'], row[f'{t}_rakpr_eggnog'] = x, y
    rows.append(row)

n = len(rows)
summary = {
    'isolates_in_aquatic_catalogue': len(xw),
    'isolates_with_rakpr_deposit_record': n,
    'identical_contig_sets': sum(r['identical_contig_set'] == 'True' for r in rows),
    'genus_agreement': sum(r['genus_agrees'] for r in rows),
    'species_agreement': sum(r['species_agrees'] for r in rows),
    'aquatic_clusters': len(a2r), 'rakpr_clusters': len(r2a),
    'aquatic_clusters_split_in_rakpr': {k: sorted(v) for k, v in a2r.items() if len(v) > 1},
    'rakpr_clusters_split_in_aquatic': {k: sorted(v) for k, v in r2a.items() if len(v) > 1},
    'trait_marker_agreement': {t: {'both_absent': v[0], 'rakpr_only': v[1], 'aquatic_only': v[2], 'both_present': v[3],
                                   'agreement': round((v[0] + v[3]) / n, 4)} for t, v in agree.items()},
}
assert n == 105 and summary['identical_contig_sets'] == 1
assert summary['genus_agreement'] == 105 and summary['species_agreement'] == 104
assert summary['aquatic_clusters'] == 62 and summary['rakpr_clusters'] == 63
assert not summary['rakpr_clusters_split_in_aquatic'] and list(summary['aquatic_clusters_split_in_rakpr']) == ['85_3']
for t in ('ectoine', 'kdp_potassium', 'dsrAB'):
    assert summary['trait_marker_agreement'][t]['agreement'] == 1.0
(ROOT / 'provenance/rakpr-concordance.json').write_text(json.dumps(summary, indent=2) + '\n')
with open(ROOT / 'provenance/rakpr-concordance.tsv', 'w') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)
print(f"RAK-PR concordance: {n} shared isolates; genus {summary['genus_agreement']}/{n}, species "
      f"{summary['species_agreement']}/{n}; {summary['aquatic_clusters']} aquatic vs {summary['rakpr_clusters']} RAK-PR clusters.")
