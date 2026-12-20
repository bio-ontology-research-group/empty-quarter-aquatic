#!/usr/bin/env python3
"""Write results/mix_clustering_c0.3.tsv: the BiG-SCAPE run table (results/mix_clustering_c0.3.run.tsv) with the family
column of one seeded repeat of the family assignment (results/family_replicates_c0.3.tsv.gz, step 25).
Seed 438 gives the family counts of the archived run of 4 December 2025 that the manuscript reports.
Also writes results/family_replicates_summary.tsv, the counts over all repeats."""
import csv, gzip, collections, sys
from pathlib import Path
RES = Path(__file__).resolve().parents[1] / "results"; ROOT = RES.parents[2]
SEED = sys.argv[1] if len(sys.argv) > 1 else "seed438"
site = {r["catalog_key"]: r["site"] for r in csv.DictReader(open(ROOT / "data/genome_files.tsv"), delimiter="\t")}
rd = csv.reader(gzip.open(RES / "family_replicates_c0.3.tsv.gz", "rt"), delimiter="\t"); h = next(rd); rows = list(rd)
j = h.index(SEED); fam = {r[0]: r[j] for r in rows}
src = list(csv.DictReader(open(RES / "mix_clustering_c0.3.run.tsv"), delimiter="\t"))
if {r["GBK"] for r in src} != set(fam): sys.exit("region names differ between the run table and the repeats")
with open(RES / "mix_clustering_c0.3.tsv", "w") as f:
    f.write("GBK\tRecord_Type\tRecord_Number\tCC\tFamily\n")
    f.writelines(f"{r['GBK']}\t{r['Record_Type']}\t{r['Record_Number']}\t{r['CC']}\t{fam[r['GBK']]}\n" for r in src)
C = collections.Counter()
for k in range(1, len(h)):
    s = collections.defaultdict(set)
    for r in rows: s[r[k]].add(site[r[0].split("__", 1)[0]])
    C[(len(s), sum(len(v) == 1 for v in s.values()))] += 1
with open(RES / "family_replicates_summary.tsv", "w") as f:
    f.write("GCFs\tsite_restricted_GCFs\tpercent_site_restricted\trepeats\n")
    f.writelines(f"{n}\t{r}\t{100 * r / n:.1f}\t{c}\n" for (n, r), c in sorted(C.items()))
print(open(RES / "family_replicates_summary.tsv").read())
