#!/usr/bin/env python3
"""Gene cluster family (GCF) summary from the BiG-SCAPE 2.0.0 mix clustering at cutoff 0.30.
Reads results/mix_clustering_c0.3.tsv (columns GBK, Record_Type, Record_Number, CC, Family; GBK = <catalog_key>__<region file>),
data/genome_files.tsv (site) and reproduction/A_genomes/results/gtdbtk_summary.tsv (class, genus).
Writes results/gcf_membership.tsv, results/gcf_table.tsv and results/gcf_summary.tsv."""
import csv, collections, sys
from pathlib import Path
RES = Path(__file__).resolve().parents[1] / "results"; ROOT = RES.parents[2]
site = {r["catalog_key"]: r["site"] for r in csv.DictReader(open(ROOT / "data/genome_files.tsv"), delimiter="\t")}
tax = {}
for r in csv.DictReader(open(ROOT / "reproduction/A_genomes/results/gtdbtk_summary.tsv"), delimiter="\t"):
    t = dict(x.split("__", 1) for x in r["classification"].split(";"))
    # a genome without a GTDB genus name is its own genus-level lineage within its family
    tax[r["user_genome"]] = (t["c"], t["g"] or f"unnamed genus of {t['f'] or t['o']} ({r['user_genome']})")
prod = {(r["catalog_key"], r["region_file"][:-4]): r["products"] for r in csv.DictReader(open(RES / "regions.tsv"), delimiter="\t")}
fam = collections.defaultdict(list); rows = []
for r in csv.DictReader(open(RES / "mix_clustering_c0.3.tsv"), delimiter="\t"):
    f = r["Family"]; g, reg = r["GBK"].split("__", 1); fam[f].append(g); rows.append((f, g, reg, site[g], tax[g][0], tax[g][1], prod[(g, reg)]))
rows.sort(key=lambda r: (r[0], r[1], r[2]))
with open(RES / "gcf_membership.tsv", "w") as f:
    f.write("gcf\tcatalog_key\tregion\tsite\tclass\tgenus\tproducts\n"); f.writelines("\t".join(r) + "\n" for r in rows)
n = len(fam); T = []
for f_, gs in fam.items():
    T.append((f_, len(gs), len(set(gs)), ",".join(sorted({site[g] for g in gs})), len({tax[g][0] for g in gs}), len({tax[g][1] for g in gs})))
with open(RES / "gcf_table.tsv", "w") as f:
    f.write("gcf\tregions\tgenomes\tsites\tn_classes\tn_genera\n")
    f.writelines("\t".join(map(str, t)) + "\n" for t in sorted(T, key=lambda t: t[0]))
pc = lambda k: f"{k}\t{100 * k / n:.1f}"
S = [("regions", f"{len(rows)}\t"), ("GCFs", f"{n}\t"), ("singleton GCFs", pc(sum(t[1] == 1 for t in T))),
     ("GCFs in one class", pc(sum(t[4] == 1 for t in T))), ("GCFs in one genus", pc(sum(t[5] == 1 for t in T))),
     ("multi-member GCFs", pc(sum(t[1] > 1 for t in T))),
     ("multi-member GCFs in one genus", f"{sum(t[1] > 1 and t[5] == 1 for t in T)}\t"),
     ("multi-member GCFs at one site", f"{sum(t[1] > 1 and ',' not in t[3] for t in T)}\t"),
     ("site-restricted GCFs", pc(sum("," not in t[3] for t in T))), ("Site 59 only", pc(sum(t[3] == "S59" for t in T))),
     ("Site 60 only", pc(sum(t[3] == "S60" for t in T))), ("shared between sites", pc(sum("," in t[3] for t in T)))]
with open(RES / "gcf_summary.tsv", "w") as f:
    f.write("quantity\tn\tpercent_of_GCFs\n"); f.writelines(f"{a}\t{b}\n" for a, b in S)
print(open(RES / "gcf_summary.tsv").read())
if len(rows) != len(prod): sys.exit(f"{len(rows)} clustered regions, {len(prod)} antiSMASH regions")
