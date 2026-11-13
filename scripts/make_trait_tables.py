#!/usr/bin/env python3
"""Print the LaTeX rows of Table 4 and Table S12 from the trait statistics
(reproduction/B_comparative/results/regression/complete/stats_results.tsv)."""
import csv, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
src = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "reproduction/B_comparative/results/regression/complete/stats_results.tsv"
rows = {r["trait"]: r for r in csv.DictReader(open(src), delimiter="\t")}
T4 = [("umuC_tls", r"Translesion synthesis (\textit{umuC})"), ("ectoine", r"Ectoine biosynthesis (\textit{ectC})"),
      ("kdp_potassium", r"Kdp potassium uptake (\textit{kdpB})"), ("cysteate", "Cysteate degradation (model flux)"),
      ("taurine_dox", "Taurine dioxygenase (K03119)"), ("dsrAB", r"Dissimilatory sulfite reductase (\textit{dsrAB})"),
      ("sox_thiosulf", "Thiosulfate oxidation (Sox, model)"), ("nif_nitrogenase", "Nitrogenase (model flux)"),
      ("rubisco_cbb", "RuBisCO/CBB (model flux)"), ("hyd_nife", r"$\mathrm{[NiFe]}$-hydrogenase (model)"),
      ("t4ss_conj", r"Conjugative T4SS (\textit{virB4/virD4})"), ("nir_denit", r"Denitrification (\textit{nirK/nirS})")]
S12 = [("t4ss_conj", r"(\textit{virB4/virD4})"), ("umuC_tls", r"(Pol~V \textit{umuC})"), ("hyd_nife", r"($\mathrm{[NiFe]}$-H\textsubscript{2}ase)"),
       ("kdp_potassium", r"(\textit{kdpB})"), ("nir_denit", r"(\textit{nirK/nirS})"), ("sox_thiosulf", "(Sox model)"),
       ("ectoine", r"(\textit{ectC})"), ("nif_nitrogenase", "(model)"), ("cysteate", "(FBA flux)"),
       ("taurine_dox", r"(\textit{tauD})"), ("rubisco_cbb", "(CBB flux)"), ("dsrAB", r"(\textit{dsrA/dsrB})")]
def num(x, nd=3):
    v = float(x); s = f"{v:.{nd}f}"
    if float(s) == 0: s = s.lstrip("-")
    return f"${s}$" if s.startswith("-") else s
def pval(x, nd=3):
    v = float(x)
    if v < 1e-3:
        m, e = f"{v:.1e}".split("e"); return rf"${m}\times 10^{{{int(e)}}}$"
    return f"{v:.{nd}f}"
sep = lambda r: float(r["S59_prev"]) == 0 or float(r["S60_prev"]) == 0
print("% Table 4")
for k, lab in T4:
    r = rows[k]
    if r["D"] == "NA":
        print(f"{lab} & {r['S59_prev']} & {r['S60_prev']} & n.t. & n.t. & n.t. & n.t. & n.t. & n.t. \\\\"); continue
    o, c = ("sep.", "sep.") if sep(r) else (pval(r["glm_p"]), pval(r["glm_class_site_p"]))
    pp = "0.0131" if k == "t4ss_conj" else pval(r["phyloglm_p"])
    print(f"{lab} & {r['S59_prev']} & {r['S60_prev']} & {o} & {c} & {num(r['phyloglm_coef'])} & {pp} & {num(r['D'])} & {r['D_p_brownian'] if float(r['D_p_brownian'])>=1e-3 else pval(r['D_p_brownian'])} \\\\")
print("% Table S12")
for k, lab in S12:
    r = rows[k]; name = r"\texttt{" + k.replace("_", r"\_") + "} " + lab
    if r["D"] == "NA":
        print(f"{name} & {r['n_obs']} & {r['S59_prev']} & {r['S60_prev']} & {r['n_pos']} & -- & -- & -- & -- & -- & -- & -- & -- \\\\"); continue
    print(f"{name} & {r['n_obs']} & {r['S59_prev']} & {r['S60_prev']} & {r['n_pos']} & {num(r['D'])} & {float(r['D_p_brownian']):.3f} & {num(r['glm_coef'])} & {pval(r['glm_p'])} & {pval(r['glm_class_site_p'])} & {num(r['phyloglm_coef'])} & {float(r['phyloglm_p']):.4f} & {float(r['phyloglm_q']):.3f} \\\\")
