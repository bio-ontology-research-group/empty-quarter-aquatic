#!/usr/bin/env python3
"""Contig counts of the Flye isolate assemblies analysed here against the RAK-PR catalogue assemblies (hifiasm)
of the same isolates, for isolates that have a pure-culture catalogue genome under the same identifier.
Reads results/checkm2_quality_report.tsv and data/rakpr/genomes.tsv; writes results/flye_vs_catalogue_contigs.tsv.
usage: 60_flye_vs_catalogue_contigs.py   (paths are relative to the package)"""
import csv, re
from pathlib import Path
A = Path(__file__).resolve().parents[1]; ROOT = A.parents[1]
cat = {r["genome_id"]: r for r in csv.DictReader(open(ROOT / "data/rakpr/genomes.tsv"), delimiter="\t")
       if r["cultivation_track"] == "pure-culture isolation"}
flye = {re.sub(r"^\d+_", "", r["Name"]): r for r in csv.DictReader(open(A / "results/checkm2_quality_report.tsv"), delimiter="\t")}
ids = sorted(g for g in cat if g in flye)
with open(A / "results/flye_vs_catalogue_contigs.tsv", "w") as f:
    f.write("isolate\tflye_contigs\tcatalogue_contigs\n")
    for g in ids: f.write(f"{g}\t{flye[g]['Total_Contigs']}\t{cat[g]['n_contigs']}\n")
fc = [int(flye[g]["Total_Contigs"]) for g in ids]; rc = [int(cat[g]["n_contigs"]) for g in ids]
print(f"matched isolates: {len(ids)}")
for t in (5, 20): print(f"more than {t} contigs: Flye {sum(v > t for v in fc)}, catalogue {sum(v > t for v in rc)}")
