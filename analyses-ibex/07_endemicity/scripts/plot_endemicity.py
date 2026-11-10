#!/usr/bin/env python3
"""Plot best-hit ANI distribution and endemicity bins for the EQ aquatic catalog."""
import csv, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

WD = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TSV = os.path.join(WD, "results", "endemicity_per_genome.tsv")
if not os.path.exists(TSV):
    TSV = os.path.join(WD, "results", "endemicity_per_genome_gtdb.tsv")
OUT = os.path.join(WD, "results", "endemicity_figure.png")

rows = []
with open(TSV) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        r = {k: (v.strip() if isinstance(v, str) else v) for k, v in r.items()}
        rows.append(r)

def ani(r):
    a = float(r["best_ani"])
    return a if a > 0 else np.nan   # no-hit -> NaN (plotted as <75 endemic bar)

S59 = [r for r in rows if r["site"] == "S59"]
S60 = [r for r in rows if r["site"] == "S60"]

fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))

# Panel A: ANI histograms by site
ax = axes[0]
bins = np.arange(74, 101, 1)
a59 = [float(r["best_ani"]) for r in S59 if float(r["best_ani"]) > 0]
a60 = [float(r["best_ani"]) for r in S60 if float(r["best_ani"]) > 0]
ax.hist(a59, bins=bins, alpha=0.6, label=f"Site 59 hypersaline (n={len(S59)})", color="#c44")
ax.hist(a60, bins=bins, alpha=0.6, label=f"Site 60 oasis (n={len(S60)})", color="#48a")
ax.axvline(95, color="k", ls="--", lw=1)
ax.text(95.1, ax.get_ylim()[1]*0.9, "95% (species)", fontsize=8)
ax.axvline(80, color="gray", ls=":", lw=1)
ax.set_xlabel("best-hit ANI to nearest global genome (%)")
ax.set_ylabel("genomes")
ax.set_title("A  best-hit ANI distribution")
ax.legend(fontsize=8)

# Panel B: stacked bins
ax = axes[1]
def frac(subset):
    n = len(subset)
    c = sum(1 for r in subset if r["endemicity"] == "cosmopolitan")
    g = sum(1 for r in subset if r["endemicity"] == "regional")
    e = sum(1 for r in subset if r["endemicity"] == "endemic")
    return [100*c/n, 100*g/n, 100*e/n]
groups = ["All\n(211)", "Site 59\n(hypersaline)", "Site 60\n(oasis)", "WGS\nisolates", "MAGs"]
subsets = [rows, S59, S60,
           [r for r in rows if r["source"] == "WGS"],
           [r for r in rows if r["source"] == "MAG"]]
data = np.array([frac(s) for s in subsets])
x = np.arange(len(groups))
cosmo = data[:, 0]; region = data[:, 1]; endem = data[:, 2]
ax.bar(x, cosmo, color="#48a", label="cosmopolitan (>=95% ANI)")
ax.bar(x, region, bottom=cosmo, color="#e9a", label="regional (80-95%)")
ax.bar(x, endem, bottom=cosmo+region, color="#c44", label="endemic-candidate (<80%/no hit)")
ax.set_xticks(x); ax.set_xticklabels(groups, fontsize=8)
ax.set_ylabel("% of genomes")
ax.set_ylim(0, 100)
ax.set_title("B  endemicity breakdown")
ax.legend(fontsize=7, loc="lower right")
for i in range(len(groups)):
    ax.text(i, cosmo[i]/2, f"{cosmo[i]:.0f}", ha="center", va="center", fontsize=7, color="white")
    if region[i] > 4: ax.text(i, cosmo[i]+region[i]/2, f"{region[i]:.0f}", ha="center", va="center", fontsize=7)

plt.tight_layout()
plt.savefig(OUT, dpi=150)
print(f"wrote {OUT}")
