#!/usr/bin/env python3
"""Pairwise comparison of SMETANA detailed tables: number of directed edges with SMETANA >= 0.10, shared edges,
and whether all scores are identical.  usage: 14_smetana_edge_compare.py TABLE [TABLE ...]"""
import csv, sys, itertools
def load(p): return {(r["receiver"],r["donor"],r["compound"]):float(r["smetana"]) for r in csv.DictReader(open(p),delimiter="\t")}
fs=sys.argv[1:]
D={"/".join(f.split("/")[-3:]):load(f) for f in fs}
for a,b in itertools.combinations(D,2):
    A={k for k,v in D[a].items() if v>=0.1}; B={k for k,v in D[b].items() if v>=0.1}
    print(f"{a} vs {b}: edges {len(A)}/{len(B)} shared {len(A&B)} identical_scores {D[a]==D[b]}")
