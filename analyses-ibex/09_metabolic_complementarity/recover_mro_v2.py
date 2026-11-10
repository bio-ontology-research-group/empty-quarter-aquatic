#!/usr/bin/env python3
"""MRO recovery v2 for S59__sediment, S60__biofilm, S59__soil.

Subsampling did not help (MRO=None even at n=8), so the blocker is composition, not
size: SMETANA's Community builds a community biomass that consumes EVERY member's
biomass, so a single member that cannot produce biomass in the merged context makes the
community minimal-medium INFEASIBLE -> MRO None, regardless of community size.

v2 strategy:
  1) Screen each model for standalone growth on the complete environment; drop non-growers
     (they can never carry biomass flux in the community). O(n), fast.
  2) On the growing members, build the SMETANA Community and compute MRO (LP). If still
     None, identify community-poisoning members by a pairwise test against an anchor
     (the highest-growth member): keep members whose 2-member community {anchor, m} grows,
     drop the rest, then recompute MRO.
  3) Report MRO on the largest growing subset; record excluded members and the final size.
Outputs: <community>_global_mro_v2.tsv and <community>_excluded.tsv / _members_v2.tsv.
"""
import csv, os
from reframed import load_cbmodel, Environment, FBA
from reframed.solvers import set_default_solver
from smetana.legacy import Community
from smetana.smetana import mro_score

import warnings; warnings.filterwarnings("ignore")
set_default_solver("scip")

ROOT = os.path.dirname(os.path.abspath(__file__))
COMM = os.path.join(ROOT, "communities")
RESULTS = os.path.join(ROOT, "results")
CROSSWALK = os.path.join(ROOT, "crosswalk.tsv")
FLAVOR = "fbc2"

TARGETS = {
    "S59__sediment": os.path.join(COMM, "global__S59__sediment.tsv"),
    "S60__biofilm":  os.path.join(COMM, "global__S60__biofilm.tsv"),
    "S59__soil":     os.path.join(COMM, "global__S59__soil.tsv"),
}

meta = {}
with open(CROSSWALK) as f:
    for row in csv.DictReader(f, delimiter="\t"):
        meta[row["model_path"]] = row["gtdb_taxon"]

_cache = {}
def model(p):
    if p not in _cache:
        _cache[p] = load_cbmodel(p, flavor=FLAVOR)
    return _cache[p]

def standalone_growth(p):
    m = model(p)
    env = Environment.complete(m, inplace=False)
    sol = FBA(m, constraints=env)
    return sol.fobj if (sol and sol.status.name == "OPTIMAL" and sol.fobj) else 0.0

def community_growth(paths):
    c = Community("t", [model(p) for p in paths])
    env = Environment.complete(c.merged, inplace=False)
    sol = FBA(c.merged, constraints=env)
    g = sol.fobj if (sol and sol.status.name == "OPTIMAL" and sol.fobj) else 0.0
    return g, c

def mro_of(paths, cobj=None):
    c = cobj or Community("t", [model(p) for p in paths])
    try:
        return mro_score(c, use_lp=True, verbose=False)[0]
    except Exception as e:
        print("    mro raised:", type(e).__name__, e, flush=True); return None

summary = []
for name, listfile in TARGETS.items():
    paths = list(dict.fromkeys(l.strip() for l in open(listfile) if l.strip()))
    print(f"\n=== {name}: {len(paths)} models ===", flush=True)

    # 1) standalone growth screen
    grow = {p: standalone_growth(p) for p in paths}
    nongrowers = [p for p in paths if grow[p] <= 1e-6]
    growers = [p for p in paths if grow[p] > 1e-6]
    print(f"  standalone non-growers: {len(nongrowers)}; growers: {len(growers)}", flush=True)
    for p in nongrowers:
        print("    nongrower:", p.split('/')[-2], meta.get(p,'?'), flush=True)

    excluded = list(nongrowers)
    g, cobj = community_growth(growers) if growers else (0.0, None)
    print(f"  growers-only community FBA growth: {g}", flush=True)
    score = mro_of(growers, cobj if g > 1e-6 else None) if len(growers) >= 2 else None

    if score is None and len(growers) >= 2:
        # 2) pairwise screen against the strongest-growing anchor
        anchor = max(growers, key=lambda p: grow[p])
        print(f"  pairwise screen vs anchor {anchor.split('/')[-2]}", flush=True)
        keep = [anchor]
        for p in growers:
            if p == anchor:
                continue
            gp, _ = community_growth([anchor, p])
            if gp > 1e-6:
                keep.append(p)
            else:
                excluded.append(p)
                print("    drop (pair w/ anchor infeasible):", p.split('/')[-2], flush=True)
        print(f"  kept {len(keep)} after pairwise screen", flush=True)
        score = mro_of(keep) if len(keep) >= 2 else None
        final = keep
    else:
        final = growers

    note = "full" if len(excluded) == 0 else f"excluded_{len(excluded)}_of_{len(paths)}"
    print(f"  -> {name} MRO(LP)={score} on n={len(final)} ({note})", flush=True)
    with open(os.path.join(RESULTS, f"{name}_global_mro_v2.tsv"), "w") as f:
        f.write("community\tsize_used\tn_total\tn_excluded\tmethod\tmro\tnote\n")
        f.write(f"{name}\t{len(final)}\t{len(paths)}\t{len(excluded)}\tmro_lp_growers\t{score}\t{note}\n")
    with open(os.path.join(RESULTS, f"{name}_excluded_v2.tsv"), "w") as f:
        f.write("model_path\tgtdb_taxon\tstandalone_growth\n")
        for p in excluded:
            f.write(f"{p}\t{meta.get(p,'?')}\t{grow.get(p,'na')}\n")
    summary.append((name, len(final), len(paths), len(excluded), score))

print("\n=== SUMMARY (community, n_used, n_total, n_excluded, MRO) ===")
for r in summary:
    print("\t".join(str(x) for x in r))
print("RECOVER_MRO_V2 DONE")
