#!/usr/bin/env python3
"""Compare each rebuilt gapsmith model with the original (shipped) one.

usage: 02_compare_models.py ORIG_DIR REBUILT_DIR KEYS OUT_TSV [ORIG_KEY_MAP]

ORIG_DIR/<key>/ and REBUILT_DIR/<key>/ hold the gapsmith `doall` outputs
(<key>-filled.xml, -draft.xml, -medium.csv, -filled-added.tsv, -all-Reactions.tbl,
-all-Pathways.tbl, -Transporter.tbl).  KEYS lists catalog keys (one per line).
ORIG_KEY_MAP (optional, two columns key<TAB>orig_key) maps a catalog key to a differently
named original directory.

Per genome the script records: byte identity of every output file; reaction, metabolite,
gene and exchange-reaction sets of the filled model (counts in each, and the size of the
symmetric difference); reactions present in both with different bounds, GPR or
stoichiometry; biomass flux on the model's own medium (the exchange bounds written by
gapsmith) with GLPK; medium compound sets; gap-filled reaction sets; and predicted-pathway
sets (Prediction == TRUE in -all-Pathways.tbl).  Solver: GLPK through cobrapy (as in the
original FBA scripts).
"""
import csv, hashlib, os, sys, gzip

import cobra
cobra.Configuration().solver = "glpk"

ORIG, REB, KEYS, OUT = sys.argv[1:5]
KEYMAP = {}
if len(sys.argv) > 5:
    for ln in open(sys.argv[5]):
        a, b = ln.rstrip("\n").split("\t")[:2]
        KEYMAP[a] = b

FILES = ["filled.xml", "draft.xml", "medium.csv", "filled-added.tsv",
         "all-Reactions.tbl", "all-Pathways.tbl", "Transporter.tbl"]


def sha(p):
    if not os.path.exists(p):
        return None
    h = hashlib.sha256()
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def find(d, key, suffix):
    for cand in (os.path.join(d, f"{key}-{suffix}"), os.path.join(d, f"{key}-{suffix}.gz")):
        if os.path.exists(cand):
            return cand
    return None


def medium(p):
    if not p:
        return set()
    with open(p) as f:
        return {r.get("compounds") or r.get("compound") for r in csv.DictReader(f)}


def added(p):
    if not p:
        return set()
    with open(p) as f:
        return {r["rxn_id"] for r in csv.DictReader(f, delimiter="\t")}


def pathways(p):
    s = set()
    if not p:
        return s
    with open(p, encoding="utf-8", errors="replace") as f:
        h = f.readline().rstrip("\n").split("\t")
        i, j = h.index("ID"), h.index("Prediction")
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if len(c) > j and c[j] == "TRUE":
                s.add(c[i].strip("|"))
    return s


def model_info(p):
    m = cobra.io.read_sbml_model(p)
    g = m.slim_optimize()
    g = 0.0 if g != g else g
    rx = {}
    for r in m.reactions:
        rx[r.id] = (round(r.lower_bound, 9), round(r.upper_bound, 9), r.gene_reaction_rule,
                    tuple(sorted((mt.id, round(c, 9)) for mt, c in r.metabolites.items())))
    return {"rx": rx, "met": {x.id for x in m.metabolites}, "gene": {x.id for x in m.genes},
            "ex": {r.id for r in m.exchanges}, "growth": g,
            "bio": [r.id for r in m.reactions if r.objective_coefficient != 0]}


keys = [k.strip() for k in open(KEYS) if k.strip()]
cols = (["key", "orig_key", "orig_present", "rebuilt_present"] + [f"identical_{f}" for f in FILES] +
        ["n_rxn_orig", "n_rxn_reb", "rxn_only_orig", "rxn_only_reb", "rxn_shared_changed",
         "n_met_orig", "n_met_reb", "met_symdiff", "n_gene_orig", "n_gene_reb", "gene_symdiff",
         "n_ex_orig", "n_ex_reb", "ex_symdiff", "growth_orig", "growth_reb", "growth_absdiff",
         "medium_n_orig", "medium_n_reb", "medium_symdiff", "gapfill_n_orig", "gapfill_n_reb",
         "gapfill_symdiff", "pwy_true_orig", "pwy_true_reb", "pwy_symdiff", "status", "note"])
with open(OUT, "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t")
    w.writeheader()
    for k in keys:
        ok = KEYMAP.get(k, k)
        od, rd = os.path.join(ORIG, ok), os.path.join(REB, k)
        row = {"key": k, "orig_key": ok}
        of = find(od, ok, "filled.xml"); rf = find(rd, k, "filled.xml")
        row["orig_present"] = int(bool(of)); row["rebuilt_present"] = int(bool(rf))
        for f in FILES:
            a, b = find(od, ok, f), find(rd, k, f)
            row[f"identical_{f}"] = "NA" if (a is None or b is None) else int(sha(a) == sha(b))
        if not of or not rf:
            row["status"] = "missing_" + ("orig" if not of else "") + ("rebuilt" if not rf else "")
            w.writerow(row); fo.flush(); continue
        try:
            A, B = model_info(of), model_info(rf)
        except Exception as e:  # report, never hide
            row["status"] = "load_error"; row["note"] = f"{type(e).__name__}: {e}"[:300]
            w.writerow(row); fo.flush(); continue
        ra, rb = set(A["rx"]), set(B["rx"])
        row.update({
            "n_rxn_orig": len(ra), "n_rxn_reb": len(rb), "rxn_only_orig": len(ra - rb),
            "rxn_only_reb": len(rb - ra), "rxn_shared_changed": sum(A["rx"][r] != B["rx"][r] for r in ra & rb),
            "n_met_orig": len(A["met"]), "n_met_reb": len(B["met"]), "met_symdiff": len(A["met"] ^ B["met"]),
            "n_gene_orig": len(A["gene"]), "n_gene_reb": len(B["gene"]), "gene_symdiff": len(A["gene"] ^ B["gene"]),
            "n_ex_orig": len(A["ex"]), "n_ex_reb": len(B["ex"]), "ex_symdiff": len(A["ex"] ^ B["ex"]),
            "growth_orig": f"{A['growth']:.6g}", "growth_reb": f"{B['growth']:.6g}",
            "growth_absdiff": f"{abs(A['growth'] - B['growth']):.3g}"})
        ma, mb = medium(find(od, ok, "medium.csv")), medium(find(rd, k, "medium.csv"))
        ga, gb = added(find(od, ok, "filled-added.tsv")), added(find(rd, k, "filled-added.tsv"))
        pa, pb = pathways(find(od, ok, "all-Pathways.tbl")), pathways(find(rd, k, "all-Pathways.tbl"))
        row.update({"medium_n_orig": len(ma), "medium_n_reb": len(mb), "medium_symdiff": len(ma ^ mb),
                    "gapfill_n_orig": len(ga), "gapfill_n_reb": len(gb), "gapfill_symdiff": len(ga ^ gb),
                    "pwy_true_orig": len(pa), "pwy_true_reb": len(pb), "pwy_symdiff": len(pa ^ pb)})
        same = (row["rxn_only_orig"] == 0 and row["rxn_only_reb"] == 0 and row["rxn_shared_changed"] == 0
                and row["met_symdiff"] == 0 and row["gene_symdiff"] == 0 and row["ex_symdiff"] == 0
                and abs(A["growth"] - B["growth"]) < 1e-9)
        row["status"] = "identical_bytes" if row["identical_filled.xml"] == 1 else (
            "identical_content" if same else "different")
        w.writerow(row); fo.flush()
print("wrote", OUT)
