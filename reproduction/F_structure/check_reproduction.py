#!/usr/bin/env python3
"""Part F check: archived auxiliary protein-family tables (excluded from the revised manuscript
supplement) are internally consistent with the per-representative search outputs. Exit 0 when all hold."""
import csv, gzip, subprocess, sys, collections
from pathlib import Path
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; RES = HERE / "results"
bad = []
before = (RES / "table_s14.tsv").read_text()
subprocess.run([sys.executable, str(HERE / "scripts/40_table_s14.py")], check=True, capture_output=True)
if (RES / "table_s14.tsv").read_text() != before: bad.append("table_s14.tsv is not what 40_table_s14.py writes")
Q = {(r["set"], r["quantity"]): r for r in csv.DictReader(open(RES / "summary.tsv"), delimiter="\t")}
T = {(r["set"], r["class"]): r for r in csv.DictReader(open(RES / "table_s14.tsv"), delimiter="\t")}
n = collections.Counter(); sp = collections.Counter(); st = collections.Counter()
for r in csv.DictReader(gzip.open(RES / "representatives.tsv.gz", "rt"), delimiter="\t"):
    n[r["set"], r["class"]] += 1; sp[r["set"]] += bool(r["swissprot_hit"]); st[r["set"]] += bool(r["afdb50_hit"])
    want = {(True, True): "both", (True, False): "sequence_only", (False, True): "structure_only", (False, False): "neither"}[bool(r["swissprot_hit"]), bool(r["afdb50_hit"])]
    if want != r["class"]: bad.append(f"class of {r['representative']} does not follow from its hits"); break
    if r["afdb50_hit"] and not (float(r["afdb50_identity"]) > 0.60 and float(r["afdb50_qcov"]) > 0.80): bad.append(f"hit of {r['representative']} is below the thresholds"); break
for S in ("WGS", "MAG"):
    v = lambda q: Q[S, q]["value"]
    for c in ("both", "sequence_only", "structure_only", "neither"):
        if n[S, c] != int(v(c)) or n[S, c] != int(T[S, c]["n"]): bad.append(f"{S} {c}: counts disagree between result tables")
    if sp[S] != int(v("swissprot_matched")) or st[S] != int(v("afdb50_matched")): bad.append(f"{S}: matched totals disagree")
print("\n".join(bad) if bad else f"part F (archived auxiliary analysis): {sum(n.values()):,} representatives in four classes verified")
sys.exit(1 if bad else 0)
