#!/usr/bin/env python3
"""Fig. 2 (cultivation workflows against amplicon sequencing) and Fig. S4 (per-sample genus overlap),
drawn from the tables written by 40_genus_inventories.py and 50_permanova.R.
usage: 60_figures.py [package_root]   (writes figures/clean/fig2_cultivation.{png,pdf}, figS4_sample_venn.{png,pdf})"""
import csv, sys, collections
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[3]
RES = ROOT / "reproduction/D_profiles/results"; OUT = ROOT / "figures/clean"
rd = lambda n: list(csv.DictReader(open(RES / n), delimiter="\t"))
COL = {"ES": "#4daf4a", "IC": "#377eb8", "EC": "#e41a1c"}; SITES = [("S59", "Site 59"), ("S60", "Site 60")]
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.spines.top": False, "axes.spines.right": False})

def venn(ax, v, title, fs=9):
    pos = {"ES": (0.5, 0.64), "IC": (0.36, 0.40), "EC": (0.64, 0.40)}
    for k, (x, y) in pos.items(): ax.add_patch(Circle((x, y), 0.27, color=COL[k], alpha=0.28, lw=0.8, ec=COL[k]))
    t = {"ES_only": (0.5, 0.78), "IC_only": (0.24, 0.33), "EC_only": (0.76, 0.33), "ES_IC": (0.36, 0.57),
         "ES_EC": (0.64, 0.57), "IC_EC": (0.5, 0.31), "all_three": (0.5, 0.49)}
    for k, (x, y) in t.items(): ax.text(x, y, v[k], ha="center", va="center", fontsize=fs)
    ax.text(0.5, 0.94, "ES", ha="center", fontsize=fs); ax.text(0.16, 0.10, "IC", ha="center", fontsize=fs); ax.text(0.84, 0.10, "EC", ha="center", fontsize=fs)
    ax.set_xlim(0, 1); ax.set_ylim(0.05, 1.0); ax.set_aspect("equal"); ax.axis("off"); ax.set_title(title, fontsize=fs + 1, fontweight="bold")

V = {r["unit"]: r for r in rd("venn_counts.tsv")}
M = rd("per_sample_metrics.tsv"); ST = {r["site"]: r for r in rd("permanova.tsv")}; PC = rd("pcoa_coordinates.tsv")
P = rd("genus_presence.tsv")

fig = plt.figure(figsize=(13.5, 8.2)); gs = fig.add_gridspec(2, 12, hspace=0.38, wspace=1.6)
def strip(ax, key, ylabel):
    xs, lab = [], []
    for i, (s, sl) in enumerate(SITES):
        for j, m in enumerate(("IC", "EC")):
            x = i * 2.6 + j; ys = [float(r[key]) for r in M if r["site"] == s and r["method"] == m]
            ax.boxplot([ys], positions=[x], widths=0.5, showfliers=False, medianprops=dict(color=COL[m], lw=1.6),
                       boxprops=dict(color=COL[m]), whiskerprops=dict(color=COL[m]), capprops=dict(color=COL[m]))
            ax.scatter([x + (k - (len(ys) - 1) / 2) * 0.07 for k in range(len(ys))], ys, color=COL[m], s=22, zorder=3)
            xs.append(x); lab.append(m)
        ax.text(i * 2.6 + 0.5, 1.02, sl, transform=ax.get_xaxis_transform(), ha="center", fontweight="bold")
    ax.set_xticks(xs); ax.set_xticklabels(lab); ax.set_ylabel(ylabel); ax.set_xlim(-0.7, 4.3)
a = fig.add_subplot(gs[0, 0:3]); strip(a, "recall", "ES-normalized recall")
b = fig.add_subplot(gs[0, 3:6]); strip(b, "enriched_ratio", "ES-normalized enriched genera"); b.set_yscale("symlog", linthresh=1); b.set_yticks([0, 1, 10, 40]); b.set_yticklabels(["0", "1", "10", "40"]); b.set_ylim(-0.1, 60)
b.annotate("59-MR-MD1\n912 / 23 = 39.65", xy=(0.86, 39.6522), xytext=(2.0, 18), fontsize=7, arrowprops=dict(arrowstyle="->", lw=0.7))
c1 = fig.add_subplot(gs[0, 6:9]); venn(c1, V["S59"], "Site 59", 10); c2 = fig.add_subplot(gs[0, 9:12]); venn(c2, V["S60"], "Site 60", 10)
dax = []
for i, (s, sl) in enumerate(SITES):
    ax = fig.add_subplot(gs[1, i * 4:i * 4 + 4 - i]); dax.append(ax); st = ST[s]
    for m in ("ES", "IC", "EC"):
        pts = [(float(r["PCoA1"]), float(r["PCoA2"])) for r in PC if r["site"] == s and r["method"].strip() == m]
        ax.scatter(*zip(*pts), color=COL[m], s=34, label=m, zorder=3)
    ax.set_xlabel(f"PCoA1 ({float(st['pcoa1_pct']):.1f}%)"); ax.set_ylabel(f"PCoA2 ({float(st['pcoa2_pct']):.1f}%)")
    ax.set_title(sl, fontweight="bold", loc="right", fontsize=10); ax.grid(color="#eeeeee", zorder=0)
    ax.text(0.02, 1.03, f"PERMANOVA: R² = {float(st['permanova_R2']):.3f}, P = {float(st['permanova_P']):.4f}\nPERMDISP: P = {float(st['permdisp_P']):.3f}",
            transform=ax.transAxes, fontsize=8, va="bottom")
    if i == 0: ax.legend(frameon=False, loc="best")
# e: phylum composition of genus inventories
G = collections.defaultdict(dict)
for r in P: G[(r["site"], r["method"])][r["genus"]] = r["phylum"]
tot = collections.Counter(p for d in G.values() for p in d.values()); top = [p for p, _ in tot.most_common(14)]
cmap = plt.get_cmap("tab20"); pc = {p: cmap(i) for i, p in enumerate(top)}; pc["other"] = "#d9d9d9"
e = fig.add_subplot(gs[1, 9:11]); xs = []; lab = []
for i, (s, sl) in enumerate(SITES):
    for j, m in enumerate(("ES", "IC", "EC")):
        x = i * 3.6 + j; cnt = collections.Counter(p if p in top else "other" for p in G[(s, m)].values()); n = sum(cnt.values()); bot = 0
        for p in ["other"] + top[::-1]:
            h = 100 * cnt[p] / n if n else 0; e.bar(x, h, bottom=bot, color=pc[p], width=0.85); bot += h
        xs.append(x); lab.append(m)
    e.text(i * 3.6 + 1, 1.02, sl, transform=e.get_xaxis_transform(), ha="center", fontweight="bold")
e.set_xticks(xs); e.set_xticklabels(lab); e.set_ylabel("Phylum composition (%)\n(presence/absence genus counts)"); e.set_ylim(0, 100)
e.legend([plt.Rectangle((0, 0), 1, 1, color=pc[p]) for p in top + ["other"]], top + ["other"], frameon=False, fontsize=7.5,
         loc="upper left", bbox_to_anchor=(1.02, 1.02), title="Phylum")
for ax, l in ((a, "a"), (b, "b"), (c1, "c"), (dax[0], "d"), (e, "e")):
    ax.text(-0.22 if l != "c" else -0.05, 1.1, l, transform=ax.transAxes, fontsize=16, fontweight="bold")
OUT.mkdir(parents=True, exist_ok=True)
for ext in ("png", "pdf"): fig.savefig(OUT / f"fig2_cultivation.{ext}", dpi=300, bbox_inches="tight")

smp = [u for u in V if u not in ("S59", "S60")]
fig, axs = plt.subplots(2, 5, figsize=(15, 6.6)); axs = axs.ravel()
order = [u for u in smp if u.startswith("59")] + [u for u in smp if u.startswith("60")]
for ax in axs: ax.axis("off")
for k, u in enumerate(order): venn(axs[k if u.startswith("59") else 5 + k - sum(x.startswith("59") for x in order)], V[u], u)
for ext in ("png", "pdf"): fig.savefig(OUT / f"figS4_sample_venn.{ext}", dpi=300, bbox_inches="tight")
