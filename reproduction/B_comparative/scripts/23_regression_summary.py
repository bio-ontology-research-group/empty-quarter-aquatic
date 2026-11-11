#!/usr/bin/env python3
"""Significance statements of the Table 4 regression for every variant directory under results/regression
(<variant>/phylo_stats/stats_results.tsv from 20_regression_variant.sh).
Usage: 23_regression_summary.py RESULTS_DIR"""
import csv, json, sys
from pathlib import Path
R = Path(sys.argv[1]) / "regression"; out = {}
for d in sorted(R.iterdir()):
    f = d / "phylo_stats/stats_results.tsv"
    if not f.exists():
        continue
    rows = {r["trait"]: r for r in csv.DictReader(open(f), delimiter="\t")}
    p = {t: float(r["phyloglm_p"]) for t, r in rows.items() if r["phyloglm_p"] not in ("NA", "")}
    pr = {t: float(r["D_p_random"]) for t, r in rows.items() if r["D_p_random"] not in ("NA", "")}
    four = ["ectoine", "kdp_potassium", "cysteate", "hyd_nife"]
    nominal = sorted(t for t, v in p.items() if v < 0.05)
    out[d.name] = {"n_finite_primary": len(p),
                   "four_lose_site_effect": "yes" if all(p.get(t, 1) > 0.05 for t in four) else "no: " + ",".join(f"{t}={p[t]:.3g}" for t in four if p.get(t, 1) <= 0.05),
                   "only_t4ss_nominal": "yes" if nominal == ["t4ss_conj"] else "no: " + ",".join(f"{t}={p[t]:.3g}" for t in nominal),
                   "all_Prandom_lt_0_001": "yes" if all(v < 0.001 for v in pr.values()) else "no: " + ",".join(f"{t}={v:.3g}" for t, v in pr.items() if v >= 0.001),
                   "phyloglm_p": p}
(R / "regression_summary.json").write_text(json.dumps(out, indent=1) + "\n")
for k, v in out.items():
    print(k, {x: y for x, y in v.items() if x != "phyloglm_p"})
