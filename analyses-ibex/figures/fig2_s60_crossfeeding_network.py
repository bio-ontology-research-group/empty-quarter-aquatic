#!/usr/bin/env python3
"""
Figure 2 - Site-60 cross-feeding network.

Directed donor -> receiver metabolic-exchange graph from SMETANA
(focal_s60_DoL_genera_detailed.tsv, 528 scored donor/receiver/compound rows).
Nodes are Site-60 genomes (labelled by genus, coloured by microhabitat); edges
are donor -> receiver exchanges kept at SMETANA >= 0.1 and coloured by compound
class. The RuBisCO/Sox Allorhizobium donors MR60-2 (41_MR60-2) and MR60-28
(14_MR60-28) are highlighted.

Side panel: metabolic resource overlap (MRO) per community, Site 59 vs Site 60,
showing uniformly high values (~0.75-0.86) with no site separation.

Output: fig2_s60_crossfeeding_network.{png,pdf}
"""

import csv
import os
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "09_metabolic_complementarity", "results")
DOL = os.path.join(RES, "focal_s60_DoL_genera_detailed.tsv")
CW = os.path.join(ROOT, "crosswalk.tsv")

OI = {
    "orange": "#E69F00", "skyblue": "#56B4E9", "green": "#009E73",
    "yellow": "#F0E442", "blue": "#0072B2", "vermillion": "#D55E00",
    "purple": "#CC79A7", "grey": "#999999",
}

SMETANA_MIN = 0.1

# microhabitat -> node colour
HAB_COLOR = {
    "surfacewater": OI["skyblue"],
    "sediment": OI["orange"],
    "biofilm": OI["green"],
}

# ModelSEED compound -> (label, class)
COMPOUND = {
    "M_cpd00129_e0": ("L-proline", "osmolyte"),
    "M_cpd10515_e0": ("Fe2+", "metal"),
    "M_cpd00028_e0": ("heme", "cofactor"),
    "M_cpd00025_e0": ("H2O2", "redox"),
    "M_cpd00084_e0": ("L-cysteine", "amino acid / S"),
}
CLASS_COLOR = {
    "osmolyte": OI["purple"],
    "metal": OI["vermillion"],
    "cofactor": OI["green"],
    "redox": OI["blue"],
    "amino acid / S": OI["orange"],
    "other": "#bdbdbd",
}

HIGHLIGHT = {"41_MR60-2-filled", "14_MR60-28-filled"}


def load_crosswalk():
    cw = {}
    with open(CW) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            cw[r["catalog_key"]] = r
    return cw


def genus(taxon):
    return taxon.split(" ")[0] if taxon else "?"


def main():
    cw = load_crosswalk()

    # aggregate edges: (donor,receiver) -> total smetana, dominant compound class
    edge_w = defaultdict(float)
    edge_cls = defaultdict(lambda: defaultdict(float))
    node_set = set()
    with open(DOL) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            try:
                s = float(r["smetana"])
            except ValueError:
                continue
            if s < SMETANA_MIN:
                continue
            d = r["donor"]; rc = r["receiver"]; cpd = r["compound"]
            node_set.add(d); node_set.add(rc)
            edge_w[(d, rc)] += s
            cls = COMPOUND.get(cpd, (None, "other"))[1]
            edge_cls[(d, rc)][cls] += s

    G = nx.DiGraph()
    for n in node_set:
        key = n.replace("-filled", "")
        row = cw.get(key, {})
        G.add_node(
            n,
            genus=genus(row.get("gtdb_taxon", "")),
            hab=row.get("microhabitat", "?"),
        )
    for (d, rc), w in edge_w.items():
        dom = max(edge_cls[(d, rc)].items(), key=lambda kv: kv[1])[0]
        G.add_edge(d, rc, weight=w, cls=dom)

    fig = plt.figure(figsize=(13.5, 7.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[2.55, 1.0], wspace=0.22,
                          left=0.02, right=0.97, top=0.9, bottom=0.08)
    ax = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])

    pos = nx.spring_layout(G, k=2.6, seed=3, weight="weight", iterations=500)
    # spread out a touch and re-centre
    xs = np.array([p[0] for p in pos.values()])
    ys = np.array([p[1] for p in pos.values()])
    cx, cy = xs.mean(), ys.mean()
    for n in pos:
        pos[n] = (1.18 * (pos[n][0] - cx), 1.05 * (pos[n][1] - cy))
    # nudge overlapping nodes apart (min pairwise spacing)
    keys = list(pos.keys())
    for _ in range(60):
        for i in range(len(keys)):
            for j in range(i + 1, len(keys)):
                a, b = keys[i], keys[j]
                dx = pos[a][0] - pos[b][0]; dy = pos[a][1] - pos[b][1]
                d = (dx * dx + dy * dy) ** 0.5
                if d < 0.42 and d > 1e-6:
                    push = (0.42 - d) / 2
                    ux, uy = dx / d, dy / d
                    pos[a] = (pos[a][0] + ux * push, pos[a][1] + uy * push)
                    pos[b] = (pos[b][0] - ux * push, pos[b][1] - uy * push)

    # node visuals
    node_colors = [HAB_COLOR.get(G.nodes[n]["hab"], OI["grey"]) for n in G.nodes]
    in_deg = dict(G.in_degree(weight="weight"))
    out_deg = dict(G.out_degree(weight="weight"))
    sizes = [400 + 140 * (in_deg[n] + out_deg[n]) for n in G.nodes]
    edgecols = ["black" if n in HIGHLIGHT else "white" for n in G.nodes]
    lws = [3.2 if n in HIGHLIGHT else 1.0 for n in G.nodes]

    # edges grouped by class for coloured legend
    for cls in CLASS_COLOR:
        es = [(u, v) for u, v, dd in G.edges(data=True) if dd["cls"] == cls]
        if not es:
            continue
        ws = [G[u][v]["weight"] for u, v in es]
        nx.draw_networkx_edges(
            G, pos, edgelist=es, ax=ax,
            edge_color=CLASS_COLOR[cls],
            width=[0.6 + 2.6 * (w / max(ws)) for w in ws],
            alpha=0.6, arrows=True, arrowsize=11,
            connectionstyle="arc3,rad=0.08",
            node_size=sizes,
        )

    nx.draw_networkx_nodes(
        G, pos, ax=ax, node_color=node_colors, node_size=sizes,
        edgecolors=edgecols, linewidths=lws,
    )

    # labels: genus + short id
    labels = {}
    for n in G.nodes:
        key = n.replace("-filled", "")
        g = G.nodes[n]["genus"]
        short = key.split("_")[-1] if key.startswith(("FLYE", "METAMDBG")) else key
        labels[n] = f"{g}\n{short}"
    nx.draw_networkx_labels(G, pos, labels=labels, ax=ax, font_size=7.6,
                            font_weight="bold")

    ax.set_title(
        "Site-60 metabolic cross-feeding (SMETANA >= 0.1): "
        "Allorhizobium autotrophs are central donors",
        fontsize=12, fontweight="bold", pad=14,
    )
    ax.axis("off")
    ax.margins(0.18)

    hab_legend = [
        Patch(facecolor=HAB_COLOR["surfacewater"], edgecolor="k", label="surface water"),
        Patch(facecolor=HAB_COLOR["sediment"], edgecolor="k", label="sediment"),
        Patch(facecolor=HAB_COLOR["biofilm"], edgecolor="k", label="biofilm"),
        Patch(facecolor="white", edgecolor="black", linewidth=3.0,
              label="RuBisCO/Sox Allorhizobium donor"),
    ]
    cls_legend = [
        Line2D([0], [0], color=CLASS_COLOR[c], lw=3, label=lbl)
        for c, lbl in [
            ("osmolyte", "osmolyte (L-proline)"),
            ("metal", "metal (Fe2+)"),
            ("cofactor", "cofactor (heme)"),
            ("redox", "redox (H2O2)"),
            ("amino acid / S", "amino acid / S (L-cys)"),
            ("other", "other compounds"),
        ]
    ]
    leg1 = ax.legend(handles=hab_legend, loc="upper left", fontsize=8.3,
                     frameon=True, framealpha=0.9, edgecolor="#cccccc",
                     title="node (microhabitat)", title_fontsize=8.6,
                     bbox_to_anchor=(-0.02, 1.0))
    ax.add_artist(leg1)
    ax.legend(handles=cls_legend, loc="lower left", fontsize=8.3,
              frameon=True, framealpha=0.9, edgecolor="#cccccc",
              title="edge (exchanged compound class)", title_fontsize=8.6,
              bbox_to_anchor=(-0.02, 0.0))

    # ---- side panel: MRO per community ----
    mro = [
        ("S59", "salt crust", 0.786),
        ("S59", "sediment", 0.752),
        ("S59", "soil", 0.861),
        ("S59", "surface water", 0.764),
        ("S60", "biofilm", 0.773),
        ("S60", "sediment", 0.763),
        ("S60", "surface water", 0.777),
    ]
    site_col = {"S59": OI["vermillion"], "S60": OI["blue"]}
    ypos = np.arange(len(mro))[::-1]
    cols = [site_col[s] for s, _, _ in mro]
    vals = [v for _, _, v in mro]
    ax_b.barh(ypos, vals, color=cols, edgecolor="black", linewidth=0.6,
              height=0.66)
    for y, v in zip(ypos, vals):
        ax_b.text(v + 0.006, y, f"{v:.3f}", va="center", ha="left",
                  fontsize=8.6)
    ax_b.set_yticks(ypos)
    ax_b.set_yticklabels([f"{s}  {h}" for s, h, _ in mro], fontsize=8.8)
    ax_b.set_xlim(0.7, 0.92)
    ax_b.set_xlabel("metabolic resource overlap (MRO)", fontsize=9.5)
    ax_b.set_title("Niche overlap is uniformly high\nwith no Site-59 / Site-60 split",
                   fontsize=10, fontweight="bold")
    ax_b.axvline(np.mean(vals), color="#444444", ls="--", lw=1.0)
    ax_b.text(np.mean(vals), len(mro) - 0.4, f"mean {np.mean(vals):.3f}",
              fontsize=8, ha="center", va="bottom", color="#444444")
    for sp in ["top", "right"]:
        ax_b.spines[sp].set_visible(False)
    ax_b.legend(handles=[
        Patch(facecolor=site_col["S59"], edgecolor="k", label="Site 59 (hypersaline)"),
        Patch(facecolor=site_col["S60"], edgecolor="k", label="Site 60 (sulfidic)"),
    ], loc="lower right", fontsize=8.0, frameon=False)
    ax_b.tick_params(labelsize=8.5)

    out_png = os.path.join(HERE, "fig2_s60_crossfeeding_network.png")
    out_pdf = os.path.join(HERE, "fig2_s60_crossfeeding_network.pdf")
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_pdf, bbox_inches="tight")
    print("wrote", out_png)
    print("wrote", out_pdf)
    print("nodes:", G.number_of_nodes(), "edges:", G.number_of_edges())


if __name__ == "__main__":
    main()
