#!/usr/bin/env python3
"""
Figure 3 - Site-59 strain-pangenome core/accessory map.

For the five Site-59 genera (Salinivibrio n=12, Halomonas n=9, Vreelandella n=8,
Idiomarina n=10, Marinobacter n=5), the presence fraction (pct) of key gene
families is shown as a matrix:
  - translesion DNA synthesis: umuC, umuD, dinB, imuAB, recA, lexA
  - ectoine osmolyte synthesis: ectA, ectB, ectC

Duplicate paralog rows (e.g. umuC_1, umuC_2) are collapsed to the maximum
presence fraction per base gene per genus. Cells with pct >= 0.95 (core) get a
bold border; accessory cells are left plain. Colour encodes presence fraction
(cividis, colourblind-friendly).

Story made visually obvious: umuCD is core in Halomonas and Vreelandella but
absent from Salinivibrio, which instead has imuAB core; ectABC is core in
Halomonas and Vreelandella.

Output: fig3_strain_pangenome_coreaccessory.{png,pdf}
"""

import csv
import os
import re
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SRC = os.path.join(ROOT, "05_strain_pangenome", "ALL_function_summary.tsv")

GENERA = [
    ("Salinivibrio", 12),
    ("Halomonas", 9),
    ("Vreelandella", 8),
    ("Idiomarina", 10),
    ("Marinobacter", 5),
]

# row order: translesion block then ectoine block
# imuA is not recovered as a separate marker; the imuAB cassette is represented
# by its imuB subunit (the geNomad/Roary call), umuCD by umuC and umuD.
TRANSLESION = ["recA", "lexA", "dinB", "umuC", "umuD", "imuB"]
ECTOINE = ["ectA", "ectB", "ectC"]
ROW_GENES = TRANSLESION + ECTOINE

ROW_LABELS = {
    "recA": "recA",
    "lexA": "lexA",
    "dinB": "dinB (Pol IV)",
    "umuC": "umuC (Pol V)",
    "umuD": "umuD (Pol V)",
    "imuB": "imuB (imuAB)",
    "ectA": "ectA",
    "ectB": "ectB",
    "ectC": "ectC",
}

CORE_THRESHOLD = 0.95


def base_gene(name):
    """Strip paralog suffix: umuC_1 -> umuC, lexA_3 -> lexA, ectD_2 -> ectD."""
    return re.sub(r"_\d+$", "", name)


def main():
    # genus -> base_gene -> max pct  (translesion + osmo_ectoine categories)
    data = defaultdict(lambda: defaultdict(float))
    wanted_cat = {"translesion", "osmo_ectoine"}
    with open(SRC) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["category"] not in wanted_cat:
                continue
            g = r["genus"]
            bg = base_gene(r["gene"])
            try:
                pct = float(r["pct"])
            except ValueError:
                continue
            if pct > data[g][bg]:
                data[g][bg] = pct

    genera = [g for g, _ in GENERA]
    M = np.full((len(ROW_GENES), len(genera)), np.nan)
    for j, g in enumerate(genera):
        for i, gene in enumerate(ROW_GENES):
            if gene in data[g]:
                M[i, j] = data[g][gene]
            else:
                M[i, j] = 0.0  # explicit absence

    fig, ax = plt.subplots(figsize=(8.8, 7.4))
    cmap = plt.get_cmap("cividis")
    norm = Normalize(vmin=0, vmax=1)
    im = ax.imshow(M, aspect="auto", cmap=cmap, norm=norm)

    # core borders + value annotations
    for i in range(len(ROW_GENES)):
        for j in range(len(genera)):
            v = M[i, j]
            if np.isnan(v):
                continue
            is_core = v >= CORE_THRESHOLD
            if is_core:
                ax.add_patch(Rectangle(
                    (j - 0.5, i - 0.5), 1, 1, fill=False,
                    edgecolor="#d62728", linewidth=2.6, zorder=5,
                ))
            txt = "-" if v == 0 else f"{v:.2f}"
            tcol = "white" if v < 0.55 else "black"
            ax.text(j, i, txt, ha="center", va="center", fontsize=8.6,
                    color=tcol,
                    fontweight="bold" if is_core else "normal")

    ax.set_xticks(range(len(genera)))
    ax.set_xticklabels(
        [f"{g}\n(n={n})" for g, n in GENERA], fontsize=9.6, fontweight="bold"
    )
    ax.xaxis.set_tick_params(pad=4)
    ax.set_yticks(range(len(ROW_GENES)))
    ax.set_yticklabels([ROW_LABELS[g] for g in ROW_GENES], fontsize=9.8)
    ax.tick_params(length=0)

    # block separators / category brackets
    sep = len(TRANSLESION) - 0.5
    ax.axhline(sep, color="white", lw=3)
    ax.axhline(sep, color="#333333", lw=1.0)
    # category labels on the right
    ax.text(len(genera) - 0.4, (len(TRANSLESION) - 1) / 2,
            "translesion\nDNA synthesis", rotation=270, va="center",
            ha="left", fontsize=10, fontweight="bold", color="#333333")
    ax.text(len(genera) - 0.4,
            len(TRANSLESION) + (len(ECTOINE) - 1) / 2,
            "ectoine\nbiosynthesis", rotation=270, va="center", ha="left",
            fontsize=10, fontweight="bold", color="#333333")
    ax.set_xlim(-0.5, len(genera) - 0.5 + 0.9)

    # gridlines
    for x in np.arange(-0.5, len(genera), 1):
        ax.axvline(x, color="white", lw=1.2)
    for y in np.arange(-0.5, len(ROW_GENES), 1):
        ax.axhline(y, color="white", lw=0.6)

    ax.set_title(
        "Site-59 strain pangenome: divergent DNA-damage tolerance and shared "
        "ectoine osmoadaptation",
        fontsize=12, fontweight="bold", pad=14,
    )

    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.13, shrink=0.6)
    cbar.set_label("presence fraction across genus genomes", fontsize=9.5)
    cbar.ax.tick_params(labelsize=8.5)

    # legend for core border
    ax.add_patch(Rectangle((-0.5, len(ROW_GENES) + 0.25), 0.0, 0.0))
    from matplotlib.patches import Patch
    core_handle = Rectangle((0, 0), 1, 1, fill=False, edgecolor="#d62728",
                            linewidth=2.6)
    ax.legend([core_handle], ["core (presence fraction >= 0.95)"],
              loc="upper center", bbox_to_anchor=(0.5, -0.10),
              frameon=False, fontsize=9.5, handlelength=1.4)

    fig.subplots_adjust(left=0.18, right=0.86, top=0.9, bottom=0.16)

    out_png = os.path.join(HERE, "fig3_strain_pangenome_coreaccessory.png")
    out_pdf = os.path.join(HERE, "fig3_strain_pangenome_coreaccessory.pdf")
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_pdf, bbox_inches="tight")
    print("wrote", out_png)
    print("wrote", out_pdf)


if __name__ == "__main__":
    main()
