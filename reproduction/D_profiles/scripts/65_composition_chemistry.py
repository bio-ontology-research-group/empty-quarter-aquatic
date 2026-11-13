#!/usr/bin/env python3
"""ES composition tables and the chemistry table for envfit.
Writes results/es_phylum_percent.tsv, es_genus_percent.tsv, es_unclassified_by_rank.tsv and chemistry_six_samples.tsv."""
import csv, collections
from pathlib import Path
import openpyxl
HERE = Path(__file__).resolve().parents[1]; ROOT = HERE.parents[1]; RES = HERE / "results"
NAME = {"S59_MR_MD1": "59-MR-MD1", "S59_MR_MD2": "59-MR-MD2", "S59_MR_SRR1": "59-MR-SR1", "S59_MR_WR1": "59-MR-WR1", "S59_MR_WR2": "59-MR-WR2",
        "S60_MR_BF1": "60-MR-BF1", "S60_MR_MD2": "60-MR-MD2", "S60_MR_WR1": "60-MR-WR1"}
tax = {r["ASV_ID"]: r for r in csv.DictReader(open(RES / "ampliseq/ASV_tax.user.tsv"), delimiter="\t")}
sp = {r["ASV_ID"]: r.get("Species", "") for r in csv.DictReader(open(RES / "ampliseq/ASV_tax_species.user.tsv"), delimiter="\t")}
rows = list(csv.DictReader(open(RES / "ampliseq/ASV_table.tsv"), delimiter="\t")); S = [c for c in rows[0] if c != "ASV_ID"]
tot = {s: sum(int(r[s]) for r in rows) for s in S}
for rank, out in (("Phylum", "es_phylum_percent.tsv"), ("Genus", "es_genus_percent.tsv")):
    n = collections.defaultdict(lambda: collections.Counter())
    for r in rows:
        t = tax[r["ASV_ID"]][rank] or "unclassified"
        for s in S: n[t][s] += int(r[s])
    with open(RES / out, "w") as o:
        o.write(rank.lower() + "\t" + "\t".join(NAME[s] for s in S) + "\n")
        for t in sorted(n, key=lambda t: -max(n[t][s] / tot[s] for s in S)):
            if max(n[t][s] / tot[s] for s in S) >= 0.001: o.write(t + "\t" + "\t".join(f"{100*n[t][s]/tot[s]:.3f}" for s in S) + "\n")
with open(RES / "es_unclassified_by_rank.tsv", "w") as o:
    o.write("site\trank\tASVs\tunclassified_ASVs\tpercent_unclassified\n")
    for site in ("S59", "S60", "all"):
        asv = [r["ASV_ID"] for r in rows if any(int(r[s]) > 0 for s in S if site == "all" or s.startswith(site))]
        for rank in ("Phylum", "Class", "Order", "Family", "Genus", "Species"):
            u = sum(1 for a in asv if not ((sp.get(a) or tax[a].get("Species", "")) if rank == "Species" else tax[a][rank]))
            o.write(f"{site}\t{rank}\t{len(asv)}\t{u}\t{100*u/len(asv):.1f}\n")
# chemistry of the six submerged samples, each in the units of its own table (waters mg/L, sediments g/kg)
wb = openpyxl.load_workbook(ROOT / "Supplementary_Tables_S1_to_S15.xlsx", read_only=True, data_only=True)
def table(sheet):
    it = [[("" if x is None else str(x).strip()) for x in r] for r in wb[sheet].iter_rows(min_row=3, values_only=True)]
    return {r[0].lower(): dict(zip(it[0][2:], r[2:])) for r in it[1:] if r[0]}
W, Sd = table("Table S2"), table("Table S3")
var = [("pH", "ph", "ph"), ("Ca", "ca", "ca"), ("K", "k", "k"), ("Mg", "mg", "mg"), ("Na", "na", "na"), ("Cl", "cl", "cl"), ("S", "so₄²⁻", "s"),
       ("Total_carbon", "total carbon", "total carbon"), ("Total_nitrogen", "total nitrogen", "total nitrogen")]
with open(RES / "chemistry_six_samples.tsv", "w") as o:
    o.write("sample\t" + "\t".join(v[0] for v in var) + "\n")
    for s in ("59-MR-WR1", "59-MR-WR2", "60-MR-WR1"):
        o.write(s + "\t" + "\t".join(f"{float(W[w][s]) * (32.06/96.06 if v == 'S' else 1):.4g}" for v, w, _ in var) + "\n")
    for s in ("59-MR-MD1", "59-MR-MD2", "60-MR-MD2"):
        o.write(s + "\t" + "\t".join(f"{float(Sd[d][s]):.4g}" for v, _, d in var) + "\n")
print(open(RES / "chemistry_six_samples.tsv").read()); print(open(RES / "es_unclassified_by_rank.tsv").read())
