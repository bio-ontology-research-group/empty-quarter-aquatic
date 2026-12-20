#!/usr/bin/env python3
"""Fig. S10 (quantitative GCF summary) and the GCF category table from results/gcf_membership.tsv.
Each region gets one of 12 broad categories from its antiSMASH product list (rules below); a GCF takes the most
frequent category of its member regions. Writes results/gcf_categories.tsv, results/gcf_category_by_partition.tsv,
results/bgc_category_by_class.tsv and figures/clean/figS10_gcf_summary.{png,pdf}."""
import csv, collections
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
RES = Path(__file__).resolve().parents[1] / "results"; ROOT = RES.parents[2]
CAT = {"Terpene": "terpene terpene-precursor",
       "RiPP": "RiPP-like azole-containing-RiPP RRE-containing lassopeptide lanthipeptide-class-i lanthipeptide-class-ii lanthipeptide-class-iii lanthipeptide-class-iv sactipeptide ranthipeptide epipeptide proteusin thioamitides triceptide darobactin",
       "Metallophore": "NI-siderophore NRP-metallophore opine-like-metallophore",
       "PKS": "T1PKS T2PKS T3PKS transAT-PKS transAT-PKS-like PKS-like hglE-KS HR-T2PKS PUFA arylpolyene resorcinol prodigiosin",
       "Betalactone": "betalactone", "Ectoine": "ectoine",
       "Signalling & Cofactor": "hserlactone cyclic-lactone-autoinducer butyrolactone furan redox-cofactor",
       "NRPS": "NRPS NRPS-like CDPS", "AA-derived": "NAGGN NAPAA acyl_amino_acids hydrogen-cyanide"}
P2C = {p: c for c, ps in CAT.items() for p in ps.split()}
ORDER = list(CAT) + ["Hybrid", "Multi-BGC region", "Other"]
COL = dict(zip(ORDER, ["#1f77b4", "#aec7e8", "#ff7f0e", "#ffbb78", "#2ca02c", "#98df8a", "#d62728", "#ff9896", "#9467bd", "#c5b0d5", "#8c564b", "#999999"]))
def category(products):
    cs = {P2C.get(p, "Other") for p in products.split("+")}
    if len(cs) == 1: return cs.pop()
    cs.discard("Other")
    if len(cs) == 1: return cs.pop()
    return "Hybrid" if cs == {"PKS", "NRPS"} else "Multi-BGC region"
M = list(csv.DictReader(open(RES / "gcf_membership.tsv"), delimiter="\t"))
for r in M: r["category"] = category(r["products"])
fam = collections.defaultdict(list)
for r in M: fam[r["gcf"]].append(r)
G = []
for g, rs in fam.items():
    c = collections.Counter(r["category"] for r in rs).most_common()
    cat = sorted([k for k, v in c if v == c[0][1]], key=ORDER.index)[0]
    sites = {r["site"] for r in rs}
    G.append({"gcf": g, "category": cat, "regions": len(rs), "partition": "shared" if len(sites) > 1 else sites.pop()})
with open(RES / "gcf_categories.tsv", "w") as f:
    f.write("gcf\tcategory\tregions\tpartition\n"); f.writelines(f"{g['gcf']}\t{g['category']}\t{g['regions']}\t{g['partition']}\n" for g in sorted(G, key=lambda g: g["gcf"]))
PART = ["S59", "shared", "S60"]; cnt = {p: collections.Counter(g["category"] for g in G if g["partition"] == p) for p in PART}
with open(RES / "gcf_category_by_partition.tsv", "w") as f:
    f.write("category\t" + "\t".join(f"{p}_n\t{p}_pct" for p in PART) + "\n")
    for c in ORDER: f.write(c + "\t" + "\t".join(f"{cnt[p][c]}\t{100 * cnt[p][c] / sum(cnt[p].values()):.1f}" for p in PART) + "\n")
    f.write("total\t" + "\t".join(f"{sum(cnt[p].values())}\t100.0" for p in PART) + "\n")
ngen = collections.Counter()
import re
for r in csv.DictReader(open(ROOT / "reproduction/A_genomes/results/gtdbtk_summary.tsv"), delimiter="\t"):
    ngen[re.search(r"c__([^;]*)", r["classification"]).group(1)] += 1
cls = collections.defaultdict(collections.Counter)
for r in M: cls[r["class"]][r["category"]] += 1
classes = sorted(ngen, key=lambda c: -ngen[c])
with open(RES / "bgc_category_by_class.tsv", "w") as f:
    f.write("class\tgenomes\t" + "\t".join(ORDER) + "\n")
    for c in classes: f.write(f"{c}\t{ngen[c]}\t" + "\t".join(str(cls[c][k]) for k in ORDER) + "\n")

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
fig = plt.figure(figsize=(14, 7.8)); gs = fig.add_gridspec(2, 3, width_ratios=[1.25, 0.9, 1.5], height_ratios=[1, 1.5], wspace=0.42, hspace=0.3)
a1 = fig.add_subplot(gs[:, 0]); y = range(len(classes))
left = [0] * len(classes)
for k in ORDER:
    v = [cls[c][k] / ngen[c] for c in classes]; a1.barh(y, v, left=left, color=COL[k], label=k); left = [l + x for l, x in zip(left, v)]
a1.set_yticks(y); a1.set_yticklabels([f"{c} (n={ngen[c]})" for c in classes]); a1.invert_yaxis(); a1.set_xlabel("BGC regions per genome")
a2 = fig.add_subplot(gs[:, 1]); yy = range(len(ORDER))
multi = [sum(1 for g in G if g["category"] == k and g["regions"] > 1) for k in ORDER]; single = [sum(1 for g in G if g["category"] == k and g["regions"] == 1) for k in ORDER]
a2.barh(yy, multi, color=[COL[k] for k in ORDER]); a2.barh(yy, single, left=multi, color=[COL[k] for k in ORDER], alpha=0.45, hatch="///", edgecolor="white")
a2.set_yticks(yy); a2.set_yticklabels(ORDER); a2.invert_yaxis(); a2.set_xlabel(f"GCFs (n = {len(G)}; hatched: singletons)")
b1 = fig.add_subplot(gs[0, 2]); n = {p: sum(cnt[p].values()) for p in PART}; T = len(G)
b1.add_patch(Circle((0.36, 0.5), 0.3, color="#0072B2", alpha=0.6)); b1.add_patch(Circle((0.64, 0.5), 0.3, color="#D55E00", alpha=0.6))
for x, p, lab in ((0.2, "S59", "GCFs"), (0.5, "shared", "shared"), (0.8, "S60", "GCFs")):
    b1.text(x, 0.53, n[p], ha="center", fontsize=17 if p != "shared" else 13, fontweight="bold"); b1.text(x, 0.40, f"{lab} ({100 * n[p] / T:.1f}%)", ha="center", fontsize=8)
b1.text(0.3, 0.86, "Site 59\nHypersaline pond", ha="center", fontweight="bold"); b1.text(0.7, 0.86, "Site 60\nOasis", ha="center", fontweight="bold")
b1.set_xlim(0, 1); b1.set_ylim(0.15, 1); b1.set_aspect("equal"); b1.axis("off")
b2 = fig.add_subplot(gs[1, 2]); lab = {"S59": "Site 59 only", "shared": "Shared", "S60": "Site 60 only"}
b2.axis("off")
cell = [[k, *[f"{100*cnt[p][k]/n[p]:.1f}" for p in PART]] for k in ORDER]
tab = b2.table(cellText=cell, colLabels=["Category", "59 only", "Shared", "60 only"], cellLoc="right", loc="center", colWidths=[.49,.17,.17,.17])
tab.auto_set_font_size(False); tab.set_fontsize(6.8); tab.scale(1, .88)
for (i,j), cell in tab.get_celld().items():
    cell.set_linewidth(.25)
    if j==0: cell.set_text_props(ha="left")
b2.set_title(f"Category share (%) within partitions: n = {n['S59']} / {n['shared']} / {n['S60']}",fontsize=7,pad=4)
a1.text(-0.45, 1.02, "a", transform=a1.transAxes, fontsize=16, fontweight="bold"); b1.text(-0.05, 1.0, "b", transform=b1.transAxes, fontsize=16, fontweight="bold")
OUT = ROOT / "figures/clean"
for ext in ("png", "pdf"): fig.savefig(OUT / f"figS10_gcf_summary.{ext}", dpi=300, bbox_inches="tight")
print(open(RES / "gcf_category_by_partition.tsv").read())
