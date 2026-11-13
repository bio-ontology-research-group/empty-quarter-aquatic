#!/usr/bin/env python3
"""Table S14 from results/representatives.tsv.gz: per catalogue and annotation class, the number of
protein-family representatives, the share of the catalogue, and length statistics.
usage: 40_table_s14.py   (paths are relative to the package)"""
import gzip, csv, statistics, collections
from pathlib import Path
RES = Path(__file__).resolve().parents[1] / "results"
LABEL = {"both": "Both sequence and structure", "structure_only": "Structure only (AFDB50)",
         "sequence_only": "Sequence only (Swiss-Prot)", "neither": "Unannotated (neither search)"}
L = collections.defaultdict(list); targets = collections.defaultdict(set)
for r in csv.DictReader(gzip.open(RES / "representatives.tsv.gz", "rt"), delimiter="\t"):
    L[r["set"], r["class"]].append(int(r["length_aa"]))
    if r["afdb50_hit"]: targets[r["set"]].add(r["afdb50_hit"])
with open(RES / "table_s14.tsv", "w") as f:
    f.write("set\tclass\tlabel\tn\tshare_percent\tmedian_aa\tmean_aa\tmin_aa\tmax_aa\tn_below_100aa\tpercent_below_100aa\n")
    for S in ("WGS", "MAG"):
        N = sum(len(v) for (s, _), v in L.items() if s == S)
        for c in ("both", "structure_only", "sequence_only", "neither"):
            v = L[S, c]; b = sum(1 for x in v if x < 100)
            med = statistics.median(v); med = int(med) if med == int(med) else med
            f.write(f"{S}\t{c}\t{LABEL[c]}\t{len(v)}\t{100*len(v)/N:.2f}\t{med}\t{statistics.mean(v):.1f}\t{min(v)}\t{max(v)}\t{b}\t{100*b/len(v):.2f}\n")
        un = L[S, "structure_only"] + L[S, "neither"]; b = sum(1 for x in un if x < 100)
        med = statistics.median(un); med = int(med) if med == int(med) else med
        f.write(f"{S}\tswissprot_unmatched\tNo Swiss-Prot match (structure only + unannotated)\t{len(un)}\t{100*len(un)/N:.2f}\t{med}\t{statistics.mean(un):.1f}\t{min(un)}\t{max(un)}\t{b}\t{100*b/len(un):.2f}\n")
print(open(RES / "table_s14.tsv").read())
