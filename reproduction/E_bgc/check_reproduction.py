#!/usr/bin/env python3
"""Part E check: the antiSMASH region counts equal Table S9 for every genome, the GCF tables follow from the
BiG-SCAPE clustering file, and the manuscript states the regenerated values. Exit 0 when all hold."""
import csv, subprocess, sys, re
from pathlib import Path
import openpyxl
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; RES = HERE / "results"
bad = []
ws = openpyxl.load_workbook(ROOT / "Supplementary_Tables_S1_to_S15.xlsx", read_only=True, data_only=True)["Table S9"]
key = {r["genome_id"]: r["catalog_key"] for r in csv.DictReader(open(ROOT / "data/genome_files.tsv"), delimiter="\t")}
it = ws.iter_rows(min_row=3, values_only=True); h = list(next(it)); s9 = {}
for r in it:
    if r[h.index("sequencing ID")]: s9[key.get(str(r[0]), str(r[0]))] = int(r[h.index("Biosynthetic Regions")] or 0)
mine = {r["catalog_key"]: int(r["regions"]) for r in csv.DictReader(open(RES / "regions_per_genome.tsv"), delimiter="\t")}
diff = [k for k in mine if s9.get(k) != mine[k]]
if len(mine) != 211 or diff: bad.append(f"region counts differ from Table S9 for {len(diff)} genomes: {diff[:5]}")
before = (RES / "gcf_summary.tsv").read_text()
subprocess.run([sys.executable, str(HERE / "scripts/40_gcf_summary.py")], check=True, capture_output=True)
if (RES / "gcf_summary.tsv").read_text() != before: bad.append("gcf_summary.tsv is not what 40_gcf_summary.py writes")
S = {r["quantity"]: r for r in csv.DictReader(open(RES / "gcf_summary.tsv"), delimiter="\t")}
tex = (ROOT / "sections/03_results.tex").read_text()
num = lambda q: f"{int(S[q]['n']):,}".replace(",", "{,}")
need = [f"formed ${num('GCFs')}$ GCFs", f"${num('singleton GCFs')}$ (${S['singleton GCFs']['percent_of_GCFs']}\\%$) were singletons",
        f"${num('GCFs in one class')}$ GCFs (${S['GCFs in one class']['percent_of_GCFs']}\\%$)", f"${num('GCFs in one genus')}$ (${S['GCFs in one genus']['percent_of_GCFs']}\\%$) to one genus",
        f"${num('site-restricted GCFs')}$ of ${num('GCFs')}$ GCFs (${S['site-restricted GCFs']['percent_of_GCFs']}\\%$)",
        f"${num('Site 59 only')}$ (${S['Site 59 only']['percent_of_GCFs']}\\%$) exclusive to Site~59", f"${num('Site 60 only')}$ (${S['Site 60 only']['percent_of_GCFs']}\\%$) to Site~60",
        f"${num('shared between sites')}$ (${S['shared between sites']['percent_of_GCFs']}\\%$)",
        f"${num('multi-member GCFs in one genus')}$ of the ${num('multi-member GCFs')}$", f"${num('multi-member GCFs at one site')}$"]
bad += [f"manuscript lacks: {n}" for n in need if n not in tex]
print("\n".join(bad) if bad else f"part E: {len(mine)} genomes, {S['regions']['n']} regions, {S['GCFs']['n']} GCFs; manuscript values match")
sys.exit(1 if bad else 0)
