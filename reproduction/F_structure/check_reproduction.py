#!/usr/bin/env python3
"""Part F check: Table S14 follows from the per-representative table, the four classes are consistent with the
two searches, and the supplement states the regenerated values. Exit 0 when all hold."""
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
tex = (ROOT / "sections/supplement.tex").read_text()
num = lambda v: f"{int(v):,}".replace(",", "{,}")
need = []
for S in ("WGS", "MAG"):
    v = lambda q: Q[S, q]["value"]; p = lambda q: Q[S, q]["percent"]
    for c in ("both", "sequence_only", "structure_only", "neither"):
        if n[S, c] != int(v(c)) or n[S, c] != int(T[S, c]["n"]): bad.append(f"{S} {c}: counts disagree between result tables")
    if sp[S] != int(v("swissprot_matched")) or st[S] != int(v("afdb50_matched")): bad.append(f"{S}: matched totals disagree")
    need += [f"${num(v('representatives'))}$", f"${num(v('swissprot_matched'))}$ representatives (${p('swissprot_matched')}\\%$)",
             f"${num(v('afdb50_matched'))}$ (${p('afdb50_matched')}\\%$, across ${num(v('afdb50_distinct_targets'))}$ AFDB50 target structures)",
             f"${num(v('structure_only'))}$ families (${p('structure_only')}\\%$ of the catalog, or ${v('structure_only_share_of_swissprot_unmatched')}\\%$ of the ${num(v('swissprot_unmatched'))}$",
             f"${num(v('neither'))}$ (${p('neither')}\\%$) had no match",
             f"${v('structure_only_fraction_ge_100aa')}\\%$ $\\ge 100~\\mathrm{{aa}}$, median ${v('structure_only_median_length_aa')}~\\mathrm{{aa}}$",
             f"median ${v('neither_median_length_aa')}~\\mathrm{{aa}}$, ${v('neither_fraction_ge_100aa')}\\%$ $\\ge 100~\\mathrm{{aa}}$"]
    for c in ("both", "sequence_only", "structure_only", "neither"):
        r = T[S, c]
        need.append(f"& {r['label']} & {int(r['n']):,} & {r['share_percent']} & {r['median_aa']} & {int(r['n_below_100aa']):,} ({float(r['percent_below_100aa']):.1f}\\%)")
bad += [f"supplement lacks: {x}" for x in need if x not in tex]
print("\n".join(bad) if bad else f"part F: {sum(n.values()):,} representatives in four classes; Table S14 and Text S2 values match")
sys.exit(1 if bad else 0)
