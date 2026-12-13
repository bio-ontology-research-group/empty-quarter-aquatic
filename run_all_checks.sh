#!/usr/bin/env bash
# Verification of the aquatic reproducibility package. Requires Python >= 3.10 with
# openpyxl; the figure step additionally needs numpy, pandas and matplotlib.
set -euo pipefail
cd "$(dirname "$0")"

echo "=== [1/7] File checksums (MANIFEST.tsv) ==="
python3 scripts/verify_manifest.py

echo "=== [2/7] Genomes, proteins and metabolic models are the analysed files ==="
python3 scripts/verify_genomes.py

echo "=== [3/7] Concordance with the Rub' al-Khali Pangenome Reference ==="
python3 scripts/check_rakpr_concordance.py

echo "=== [4/7] Manuscript numbers against the evidence tables ==="
python3 scripts/audit_manuscript.py > /dev/null
echo "audit_manuscript.py: all assertions passed."

echo "=== [5/7] Phylogenetic regression, pangenome, cross-feeding and structural outputs ==="
python3 - <<'PY'
import csv, json
from pathlib import Path
with open('provenance/review-loop/05-revision-round2/reproduction/diagnostic-tests.tsv') as f:
    rows = {r['trait'].strip('"'): r for r in csv.DictReader(f, delimiter='\t')}
assert len(rows) == 12
t4 = rows['t4ss_conj']
assert abs(float(t4['coef']) - 1.39760794704753) < 1e-6 and abs(float(t4['p']) - 0.0131236273852248) < 1e-6
assert abs(float(rows['ectoine']['class_p']) - 9.1257714435052e-06) < 1e-12
assert len(list(csv.DictReader(open('analyses-ibex/05_strain_pangenome/ALL_function_summary.tsv'), delimiter='\t'))) > 0
assert len(list(csv.DictReader(open('analyses-ibex/09_metabolic_complementarity/results/focal_s60_DoL_genera_detailed.tsv'), delimiter='\t'))) > 0
# Replicon contigs against the RAK-PR assemblies of the same isolates.
paf = lambda n: [l.split('\t') for l in open(f'analyses-ibex/14_rakpr_concordance/replicon/{n}')]
a = paf('MR60-28_contig_1_vs_rakpr.paf'); assert len(a) == 1 and a[0][9] == a[0][10] == '233977'
b = paf('MR60-2_contig_3_vs_rakpr.paf'); assert sum(int(x[9]) for x in b) == 298537 and all(x[5] == 'ptg000004l' for x in b)
print("Verified regression, pangenome, cross-feeding, structural and replicon outputs.")
PY

echo "=== [6/7] Supplementary workbook structure ==="
python3 - <<'PY'
import openpyxl
wb = openpyxl.load_workbook('Supplementary_Tables_S1_to_S15.xlsx', data_only=True)
expected = ['Supplementary table list'] + [f'Table S{i}' for i in range(1, 16)]
assert wb.sheetnames == expected, wb.sheetnames
for name in expected:
    assert wb[name].max_row >= 5, name
print(f"Verified {len(expected)} sheets.")
PY

echo "=== [7/7] Re-executed analyses (reproduction/) agree with the recorded comparison ==="
for part in A_genomes B_comparative C_models; do
  (cd "reproduction/$part" && python3 check_reproduction.py > /dev/null)
  echo "reproduction/$part: every difference from the manuscript is listed with its cause."
done
for part in D_profiles E_bgc; do
  (cd "reproduction/$part" && python3 check_reproduction.py > /dev/null)
  echo "reproduction/$part: the manuscript states the regenerated values."
done
for part in F_structure G_candidate_families; do
  (cd "reproduction/$part" && python3 check_reproduction.py > /dev/null)
  echo "reproduction/$part: archived auxiliary tables agree with their inputs; excluded from the current manuscript."
done
echo "=== ALL CHECKS PASSED ==="
