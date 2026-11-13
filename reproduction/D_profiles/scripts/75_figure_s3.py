#!/usr/bin/env python3
"""Fig. S3: alpha diversity of the eight ES libraries and unweighted UniFrac principal coordinates of the six
submerged samples with fitted chemistry vectors, from the tables written by 70_diversity.R.
usage: 75_figure_s3.py [package_root]   (writes figures/clean/figS3_alphadiv_unifrac.{png,pdf})"""
import csv, sys
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[3]
RES = ROOT / "reproduction/D_profiles/results"; OUT = ROOT / "figures/clean"
rd = lambda n: list(csv.DictReader(open(RES / n), delimiter="\t"))
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.spines.top": False, "axes.spines.right": False})
COL = {"Site 59": "#0072B2", "Site 60": "#D55E00"}; MK = {"Surface water": "^", "Sediment": "o", "Shoreline soil": "s", "Biofilm": "D"}
S5 = rd("table_s5.tsv"); Q = {r["quantity"]: r["value"] for r in rd("diversity_stats.tsv")}
fig = plt.figure(figsize=(13.5, 5.2)); gs = fig.add_gridspec(2, 4, width_ratios=[1, 1, 0.25, 2.3], wspace=0.5, hspace=0.45)
metrics = [("asv_richness", "ASV richness", True), ("chao1", "Chao1", True), ("shannon_ln", "Shannon (ln)", False), ("simpson", "Simpson", False)]
for k, (key, lab, log) in enumerate(metrics):
    ax = fig.add_subplot(gs[k // 2, k % 2])
    for site, x0 in (("Site 59", 0), ("Site 60", 1)):
        rows = [r for r in S5 if r["site"] == site]
        for i, r in enumerate(rows):
            ax.scatter(x0 + (i - (len(rows) - 1) / 2) * 0.13, float(r[key]), marker=MK[r["microhabitat"]], s=38, color=COL[site], edgecolor="black", lw=0.5, zorder=3)
    if log: ax.set_yscale("log")
    ax.set_xticks([0, 1]); ax.set_xticklabels(["Site 59", "Site 60"]); ax.set_xlim(-0.6, 1.6); ax.set_title(lab, fontsize=9.5, fontweight="bold")
    if k == 0: ax.text(-0.42, 1.18, "a", transform=ax.transAxes, fontsize=16, fontweight="bold")
ax = fig.add_subplot(gs[:, 3])
P = rd("unifrac_pcoa.tsv"); hab = {r["sample"]: (r["site"], r["microhabitat"]) for r in S5}
for r in P:
    site, h = hab[r["sample"]]; x, y = float(r["PCo1"]), float(r["PCo2"])
    ax.scatter(x, y, marker=MK[h], s=90, color=COL[site], edgecolor="black", lw=0.6, zorder=3)
    ax.annotate(r["sample"], (x, y), xytext=(7, 6), textcoords="offset points", fontsize=8)
E = rd("unifrac_envfit.tsv"); sc = 0.33
for i, r in enumerate(E):
    r2 = float(r["r2"]); x, y = sc * float(r["PCo1"]) * r2 ** 0.5, sc * float(r["PCo2"]) * r2 ** 0.5
    ax.annotate("", xy=(x, y), xytext=(0, 0), arrowprops=dict(arrowstyle="->", lw=1.3 if r2 >= 0.9 else 0.7, color="black" if r2 >= 0.9 else "#777777"))
    ax.text(x * 1.1 + 0.005, y * 1.1 + (0.012 if i % 2 else -0.012), r["variable"].replace("_", " "), fontsize=7.5, fontweight="bold" if r2 >= 0.9 else "normal",
            color="black" if r2 >= 0.9 else "#555555", va="center")
ax.axhline(0, color="#bbbbbb", lw=0.6, ls="--", zorder=0); ax.axvline(0, color="#bbbbbb", lw=0.6, ls="--", zorder=0)
ax.set_xlabel(f"PCo1 ({Q['unifrac_PCo1_percent']}%)"); ax.set_ylabel(f"PCo2 ({Q['unifrac_PCo2_percent']}%)"); ax.set_title("Unweighted UniFrac, submerged samples", fontsize=10, fontweight="bold")
ax.text(-0.12, 1.06, "b", transform=ax.transAxes, fontsize=16, fontweight="bold")
h = [plt.Line2D([], [], marker="o", ls="", color=c, markeredgecolor="black", label=s) for s, c in COL.items()] + \
    [plt.Line2D([], [], marker=m, ls="", color="white", markeredgecolor="black", label=l) for l, m in MK.items()]
ax.legend(handles=h, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=8)
OUT.mkdir(parents=True, exist_ok=True)
for ext in ("png", "pdf"): fig.savefig(OUT / f"figS3_alphadiv_unifrac.{ext}", dpi=300, bbox_inches="tight")
