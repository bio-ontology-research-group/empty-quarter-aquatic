#!/usr/bin/env python3
"""Genus read counts per environmental sample from the nf-core/ampliseq DADA2 output
(ASV_table.tsv and ASV_tax.user.tsv, SBDI-GTDB R10-RS226-1 taxonomy).
ASVs without a genus assignment, and chloroplast or mitochondrial ASVs, are left out.
usage: 30_es_genus_table.py [package_root]"""
import csv, sys, collections
from pathlib import Path
ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[3]
RES = ROOT / "reproduction/D_profiles/results"
tax = {r["ASV_ID"]: r for r in csv.DictReader(open(RES / "ampliseq/ASV_tax.user.tsv"), delimiter="\t")}
counts = collections.Counter(); phylum = {}; tot = collections.Counter(); kept = collections.Counter()
n_asv = n_tax = n_genus = 0
for r in csv.DictReader(open(RES / "ampliseq/ASV_table.tsv"), delimiter="\t"):
    n_asv += 1
    t = tax.get(r["ASV_ID"])
    for s, v in r.items():
        if s != "ASV_ID": tot[s] += int(v)
    if t is None: continue
    n_tax += 1
    if not t["Genus"] or t["Domain"] not in ("Bacteria", "Archaea"): continue
    if "Chloroplast" in t.values() or "Mitochondria" in t.values(): continue
    n_genus += 1; phylum[t["Genus"]] = t["Phylum"]
    for s, v in r.items():
        if s != "ASV_ID" and int(v) > 0: counts[(s, t["Genus"])] += int(v); kept[s] += int(v)
def canon(s):                      # S59_MR_SRR1 -> 59-SR1
    site, _, smp = s.split("_")
    value = site[1:] + "-" + smp.replace("SRR", "SR")
    return "60-MD1" if value == "60-MD2" else value
with open(RES / "es_genus_counts.tsv", "w") as f:
    f.write("sample\tgenus\tphylum\treads\n")
    for (s, g), v in sorted(counts.items()): f.write(f"{canon(s)}\t{g}\t{phylum[g]}\t{v}\n")
with open(RES / "es_summary.tsv", "w") as f:
    f.write("sample\treads\treads_in_genus_assigned_ASVs\tgenera\n")
    for s in sorted(tot): f.write(f"{canon(s)}\t{tot[s]}\t{kept[s]}\t{sum(1 for k in counts if k[0] == s)}\n")
    f.write(f"# ASVs {n_asv}; with taxonomy row {n_tax}; with genus {n_genus}\n")
print(open(RES / "es_summary.tsv").read())
if n_tax != n_asv: sys.exit(f"taxonomy table covers {n_tax} of {n_asv} ASVs")
