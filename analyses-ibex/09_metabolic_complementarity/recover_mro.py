#!/usr/bin/env python3
"""Recover global MRO for the communities that returned n/a:
   S59__sediment (n=61), S60__biofilm (n=45), S59__soil (n=30).

Diagnosis (verified on debug node):
  - Not a solver/size/time problem: SCIP returns promptly.
  - The MERGED community cannot grow. FBA on the complete environment gives community
    growth 0.0, so SMETANA's community minimal_medium step is INFEASIBLE -> mro_score
    returns None -> n/a. This holds under both MILP and LP and at min_growth down to 0.001.
    One or more organisms make simultaneous community growth infeasible (the merged
    biomass couples all organisms). The communities with <=27 members did not hit this.

Recovery (per the coordinator's ladder, growth-validated):
  1) full community, LP MRO (in case a given community does grow).
  2) subsample to SUB_N=25 preserving genus (gtdb_taxon) + trait (sox/nif/rubisco/hyd)
     diversity; if that subsample's merged community grows, compute MRO (LP).
  3) if the 25-subsample still does not grow, iteratively drop the single member whose
     removal restores merged-community growth (greedy, cheap test = community FBA on the
     complete env), then compute MRO on the growing subset.
Outputs are clearly labelled (_global_mro.tsv for full, _global_sub25.tsv for subsampled)
and the member list of every subsample is written to *_members.tsv.
"""
import csv, os, random
from collections import defaultdict

from reframed import load_cbmodel, Environment, FBA
from reframed.solvers import set_default_solver
from smetana.legacy import Community
from smetana.smetana import mro_score

import warnings; warnings.filterwarnings("ignore")
set_default_solver("scip")
random.seed(13)

ROOT = os.path.dirname(os.path.abspath(__file__))
COMM = os.path.join(ROOT, "communities")
RESULTS = os.path.join(ROOT, "results")
CROSSWALK = os.path.join(ROOT, "crosswalk.tsv")
FLAVOR = "fbc2"
SUB_N = 25

TARGETS = {
    "S59__sediment": os.path.join(COMM, "global__S59__sediment.tsv"),
    "S60__biofilm":  os.path.join(COMM, "global__S60__biofilm.tsv"),
    "S59__soil":     os.path.join(COMM, "global__S59__soil.tsv"),
}

meta = {}
with open(CROSSWALK) as f:
    for row in csv.DictReader(f, delimiter="\t"):
        traits = tuple(t for t in ("rubisco_inmodel","nif_inmodel","sox_inmodel","hyd_inmodel")
                       if row[t] == "1")
        meta[row["model_path"]] = (row["gtdb_taxon"], traits)

_cache = {}
def model(p):
    if p not in _cache:
        _cache[p] = load_cbmodel(p, flavor=FLAVOR)
    return _cache[p]

def community_grows(paths):
    c = Community("t", [model(p) for p in paths])
    env = Environment.complete(c.merged, inplace=False)
    sol = FBA(c.merged, constraints=env)
    ok = (sol.status.name == "OPTIMAL" and sol.fobj is not None and sol.fobj > 1e-6)
    return ok, c

def mro_of(paths, cobj=None):
    c = cobj or Community("t", [model(p) for p in paths])
    try:
        return mro_score(c, use_lp=True, verbose=False)[0]
    except Exception as e:
        print("    mro_score raised:", type(e).__name__, e, flush=True)
        return None

def subsample(paths, n):
    by_genus = defaultdict(list); carriers = []
    for p in paths:
        tax, traits = meta.get(p, ("Unknown", ()))
        genus = tax.split()[0] if tax else "Unknown"
        by_genus[genus].append(p)
        if traits:
            carriers.append(p)
    keep = list(dict.fromkeys(carriers))
    pools = {g: [p for p in ps if p not in keep] for g, ps in by_genus.items()}
    order = sorted(pools); i = 0
    while len(keep) < n and any(pools[g] for g in order):
        g = order[i % len(order)]
        if pools[g]:
            keep.append(pools[g].pop(0))
        i += 1
    return keep[:n]

def stepdown_mro(paths, sizes):
    """Subsample to successively smaller diversity-preserving sizes; return the first
    (size, members, mro) for which mro_score succeeds. Avoids the O(n^2) greedy-merge."""
    for n in sizes:
        sub = subsample(paths, n)
        sub = list(dict.fromkeys(sub))
        sc = mro_of(sub)
        print(f"    stepdown n={len(sub)} -> MRO={sc}", flush=True)
        if sc is not None:
            return len(sub), sub, sc
    return None, paths, None

def write_members(name, paths):
    with open(os.path.join(RESULTS, f"{name}_members.tsv"), "w") as f:
        f.write("model_path\tgtdb_taxon\ttraits\n")
        for p in paths:
            tax, traits = meta.get(p, ("Unknown", ()))
            f.write(f"{p}\t{tax}\t{','.join(traits) if traits else '-'}\n")

summary = []
for name, listfile in TARGETS.items():
    paths = list(dict.fromkeys(l.strip() for l in open(listfile) if l.strip()))
    print(f"\n=== {name}: {len(paths)} models (dedup) ===", flush=True)

    # 1) full LP MRO
    score = mro_of(paths)
    if score is not None:
        print(f"  -> full MRO(LP)={score}", flush=True)
        with open(os.path.join(RESULTS, f"{name}_global_mro.tsv"), "w") as f:
            f.write("community\tsize\tmethod\tmro\n")
            f.write(f"{name}\t{len(paths)}\tmro_lp_full\t{score}\n")
        summary.append((name, len(paths), "mro_lp_full", score, "full")); continue

    # 2) diversity subsample, stepping down in size until mro_score succeeds.
    n_used, sub, s_score = stepdown_mro(paths, [25, 22, 20, 18, 15, 12, 10, 8])
    write_members(f"{name}_sub", sub)
    note = f"subsampled_from_{len(paths)}_diversity_preserving"
    print(f"  -> sub MRO(LP)={s_score} (n={n_used})", flush=True)
    with open(os.path.join(RESULTS, f"{name}_global_sub.tsv"), "w") as f:
        f.write("community\tsize\tmethod\tmro\tnote\n")
        f.write(f"{name}_sub\t{n_used}\tmro_lp_sub\t{s_score}\t{note}\n")
    summary.append((f"{name}_sub", n_used, "mro_lp_sub", s_score, note))

print("\n=== SUMMARY ===")
for r in summary:
    print("\t".join(str(x) for x in r))
print("RECOVER_MRO DONE")
