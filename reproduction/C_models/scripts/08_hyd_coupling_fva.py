#!/usr/bin/env python3
"""Solver-independent version of the dem123 'hyd_coupled' test.

dem123.py scores hydrogenase coupling as 'some hydrogenase reaction carries |flux| > 1e-6 in the single
FBA optimum returned with nitrogenase forced to >= 50% of its loopless flux'. That optimum is not
unique, so the call depends on which alternative optimum the LP solver returns. Here the same
constraints are applied (biomass >= 10% max, CO2/H2/N2-type exchanges opened exactly as in dem123,
nitrogenase lower bound = min(0.5 * loopless flux, ub)) and flux variability analysis is run on the
hydrogenase reactions at 100% of the optimum and at 0% (any feasible state).
  coupled_obligatory: some hydrogenase has min |flux| > 1e-6 at the optimum
  coupled_possible:   some hydrogenase has max |flux| > 1e-6 at the optimum

usage: 08_hyd_coupling_fva.py MODELS_DIR DEM123_TSV OUT_TSV
"""
import csv, glob, os, sys
import cobra
from cobra.flux_analysis import flux_variability_analysis, loopless_solution
cobra.Configuration().solver = "glpk"

MD, DEM, OUT = sys.argv[1:4]
HYD = ["1.12.7.2", "1.12.99.6", "1.12.1.2", "1.12.1.3", "1.12.2.1"]


def ec2seed(rt):
    d = {}
    with open(rt, encoding="utf-8", errors="replace") as f:
        h = f.readline().rstrip("\n").split("\t"); ix = {n: i for i, n in enumerate(h)}
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if ix["dbhit"] >= len(c):
                continue
            for s in [t for t in c[ix["dbhit"]].split() if t.startswith("rxn")]:
                if c[ix["ec"]].strip():
                    d.setdefault(c[ix["ec"]].strip(), set()).add(s)
    return d


rows = [r for r in csv.DictReader(open(DEM), delimiter="\t") if r["nif_flux_capable"] == "1"]
with open(OUT, "w") as fo:
    fo.write("key\ttax\tobjective\tnif_rxn\tnif_lb\thyd_rxns\tmax_abs_hyd_at_opt\tmin_abs_hyd_at_opt\tcoupled_possible\tcoupled_obligatory\n")
    for r in rows:
        k = r["ok"]
        m = cobra.io.read_sbml_model(glob.glob(os.path.join(MD, k, "*-filled.xml"))[0])
        ecs = ec2seed(glob.glob(os.path.join(MD, k, "*-all-Reactions.tbl"))[0])
        ids = {x.id for x in m.reactions}
        f = lambda seeds: [f"{s}_c0" for s in seeds if f"{s}_c0" in ids]
        maxbio = m.slim_optimize()
        bio = [x for x in m.reactions if x.objective_coefficient != 0]
        bio[0].lower_bound = 0.1 * maxbio
        for ex in ("EX_cpd00011_e0", "EX_cpd00528_e0", "EX_cpd11640_e0"):
            if ex in ids and m.reactions.get_by_id(ex).lower_bound > -1e-6:
                m.reactions.get_by_id(ex).lower_bound = -10
        nit = f(ecs.get("1.18.6.1", set()))
        hyd = sorted({h for e in HYD for h in f(ecs.get(e, set()))})
        nr = m.reactions.get_by_id(nit[0])
        # loopless nitrogenase flux exactly as dem123.loopless_flux (objective = reaction, max, else min)
        def llflux(rid):
            m.objective = m.reactions.get_by_id(rid); m.objective_direction = "max"
            v = m.slim_optimize(); v = v if v == v else 0
            if abs(v) < 1e-9:
                m.objective_direction = "min"; v = m.slim_optimize(); v = v if v == v else 0
                if abs(v) < 1e-9:
                    return 0.0
            return loopless_solution(m).fluxes.get(rid, 0.0)
        nflux = max(abs(llflux(x)) for x in nit)  # leaves the objective on nit[-1], as in dem123
        if nr.upper_bound > 0:
            nr.lower_bound = min(0.5 * nflux, nr.upper_bound)
        res = []
        for label in ("dem123_objective", "biomass_objective"):
            with m:
                if label == "biomass_objective":
                    m.objective = bio[0]; m.objective_direction = "max"
                fva = flux_variability_analysis(m, reaction_list=hyd, fraction_of_optimum=1.0) if hyd else None
            mx = max((max(abs(a), abs(b)) for a, b in zip(fva["minimum"], fva["maximum"])), default=0.0) if hyd else 0.0
            mn = max((0.0 if a <= 1e-9 and b >= -1e-9 else min(abs(a), abs(b)) for a, b in zip(fva["minimum"], fva["maximum"])), default=0.0) if hyd else 0.0
            res.append((label, mx, mn))
        for label, mx, mn in res:
            fo.write(f"{k}\t{r['tax']}\t{label}\t{nit[0]}\t{nr.lower_bound:.4g}\t{','.join(hyd)}\t{mx:.4g}\t{mn:.4g}\t{int(mx > 1e-6)}\t{int(mn > 1e-6)}\n")
print("wrote", OUT)
