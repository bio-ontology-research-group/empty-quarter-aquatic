#!/usr/bin/env python3
"""
Figure 1 - Site-60 RuBisCO megaplasmid synteny.

rbcL (RuBisCO large subunit) sits on a shared ~234 kb plasmid in three
independent Site-60 Allorhizobium genomes (MR60-2 contig_3, MR60-28 contig_1,
EQ60_MAG03 ctg1401, all ~233,985 bp), whereas every Site-59 rbcL is chromosomal.

Real gene coordinates are taken from the geNomad per-genome gene-annotation
tables pulled from IBEX (figures/data/*.tsv). The three megaplasmid contigs are
circular permutations of one another, so the tracks are aligned on rbcL.

Output: fig1_rubisco_megaplasmid_synteny.{png,pdf}
"""

import csv
import os
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, Patch, PathPatch
from matplotlib.path import Path

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")

# Okabe-Ito colorblind-friendly palette
OI = {
    "orange": "#E69F00",
    "skyblue": "#56B4E9",
    "green": "#009E73",
    "yellow": "#F0E442",
    "blue": "#0072B2",
    "vermillion": "#D55E00",
    "purple": "#CC79A7",
    "grey": "#999999",
    "black": "#000000",
}

RBCL_COLOR = OI["vermillion"]
HYD_COLOR = OI["blue"]
SOX_COLOR = OI["green"]
OTHER_ANNOT = "#8a8a8a"
HYPOTH = "#d9d9d9"

TRACKS = [
    ("MR60-2 (WGS, isolate)", "contig_3", "MR60-2_contig_3.tsv"),
    ("MR60-28 (WGS, isolate)", "contig_1", "MR60-28_contig_1.tsv"),
    ("EQ60_MAG03 (MAG)", "ctg1401", "MAG03_ctg1401.tsv"),
]


def load(fname):
    with open(os.path.join(DATA, fname)) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def kos(acc):
    if not acc or acc == "NA":
        return set()
    return {x for x in acc.split(";") if x and x[0] == "K"}


def classify(row):
    """Return (category, label_or_None) for a gene row."""
    acc = row.get("annotation_accessions") or ""
    desc = (row.get("annotation_description") or "").lower()
    if "K08965" in acc or "rubisco_large" in desc or (
        "ribulose" in desc and "large" in desc
    ):
        return "rbcl", "rbcL"
    if "hydrogenase" in desc or "ni,fe-hydrogenase" in desc:
        return "hyd", None
    if "sox" in desc or "sulfur-oxidizing" in desc or "thiosulfate" in desc:
        return "sox", None
    if acc and acc != "NA":
        return "annot", None
    return "hypoth", None


def gene_x(start, end, rbcl_start):
    """Shift coordinates so each track's rbcL starts at x=0 (kb)."""
    return (start - rbcl_start) / 1000.0, (end - rbcl_start) / 1000.0


def main():
    fig = plt.figure(figsize=(13, 9.0))
    gs = fig.add_gridspec(
        2, 2, width_ratios=[4.2, 1.0], height_ratios=[3.0, 1.7],
        wspace=0.18, hspace=0.32, left=0.06, right=0.985,
        top=0.93, bottom=0.07,
    )
    ax = fig.add_subplot(gs[0, 0])
    ax_in = fig.add_subplot(gs[0, 1])
    ax_zoom = fig.add_subplot(gs[1, 0])

    track_data = []
    rbcl_starts = []
    for label, contig, fname in TRACKS:
        rows = load(fname)
        rbcl_s = None
        for r in rows:
            if classify(r)[0] == "rbcl":
                rbcl_s = int(r["start"])
        rbcl_starts.append(rbcl_s)
        track_data.append((label, contig, rows, rbcl_s))

    n = len(track_data)
    track_y = {i: (n - 1 - i) * 1.0 for i in range(n)}
    arrow_h = 0.30

    # Collect KO -> per-track gene x-centre for homology links
    ko_pos = [defaultdict(list) for _ in range(n)]

    for i, (label, contig, rows, rbcl_s) in enumerate(track_data):
        y = track_y[i]
        L = int(rows[-1]["end"])
        xs, xe = gene_x(0, L, rbcl_s)
        # backbone
        ax.plot([xs, xe], [y, y], color="#cccccc", lw=1.0, zorder=1,
                solid_capstyle="round")
        for r in rows:
            s = int(r["start"]); e = int(r["end"]); strand = int(r["strand"])
            cat, _ = classify(r)
            x0, x1 = gene_x(s, e, rbcl_s)
            if cat == "rbcl":
                col = RBCL_COLOR; z = 6; lw = 0.6
            elif cat == "hyd":
                col = HYD_COLOR; z = 5; lw = 0.4
            elif cat == "sox":
                col = SOX_COLOR; z = 5; lw = 0.4
            elif cat == "annot":
                col = OTHER_ANNOT; z = 3; lw = 0.2
            else:
                col = HYPOTH; z = 2; lw = 0.2
            length = x1 - x0
            if strand >= 0:
                xstart, dx = x0, length
            else:
                xstart, dx = x1, -length
            hw = arrow_h
            head = min(abs(length) * 0.6, 1.6)
            ax.add_patch(
                FancyArrow(
                    xstart, y, dx, 0,
                    width=hw * 0.62, head_width=hw, head_length=head,
                    length_includes_head=True, color=col, lw=lw,
                    edgecolor="black" if cat == "rbcl" else col, zorder=z,
                )
            )
            for k in kos(r.get("annotation_accessions")):
                ko_pos[i][k].append((x0 + x1) / 2.0)
        # track label
        ax.text(xs - 6, y + 0.34, label, ha="left", va="bottom",
                fontsize=10.5, fontweight="bold")
        ax.text(xs - 6, y + 0.16,
                f"{contig}  |  {L/1000:.1f} kb plasmid", ha="left", va="bottom",
                fontsize=8.0, color="#666666")

    # Homology ribbons between adjacent tracks (KO shared & single-copy both sides)
    for i in range(n - 1):
        yA = track_y[i]; yB = track_y[i + 1]
        shared = set(ko_pos[i]) & set(ko_pos[i + 1])
        for k in shared:
            pa = ko_pos[i][k]; pb = ko_pos[i + 1][k]
            if len(pa) != 1 or len(pb) != 1:
                continue
            xa = pa[0]; xb = pb[0]
            if abs(xa - xb) > 12:  # circular-permutation outliers, skip ribbon
                continue
            yA0 = yA - arrow_h * 0.55
            yB0 = yB + arrow_h * 0.55
            ym = (yA0 + yB0) / 2
            verts = [
                (xa, yA0), (xa, ym), (xb, ym), (xb, yB0),
                (xb + 0.0, yB0), (xb, ym), (xa, ym), (xa, yA0),
            ]
            # simple shaded quad via Path
            path = Path(
                [(xa, yA0), (xb, yB0)], [Path.MOVETO, Path.LINETO]
            )
            ax.plot([xa, xb], [yA0, yB0], color="#bdbdbd", lw=0.45,
                    alpha=0.55, zorder=1.5)

    # rbcL guide line at x=0
    ax.axvline(0, color=RBCL_COLOR, lw=0.7, ls=":", alpha=0.6, zorder=1)

    # scale bar (20 kb)
    xs_all = min(gene_x(0, 0, s)[0] for s in rbcl_starts)
    bar_x0 = -90
    bar_y = -0.65
    ax.plot([bar_x0, bar_x0 + 20], [bar_y, bar_y], color="black", lw=2.4,
            solid_capstyle="butt")
    ax.text(bar_x0 + 10, bar_y - 0.18, "20 kb", ha="center", va="top",
            fontsize=9)

    ax.set_xlim(-100, 140)
    ax.set_ylim(-1.1, n - 0.05 + 0.6)
    ax.set_yticks([])
    ax.set_xlabel("position relative to rbcL start (kb)", fontsize=10)
    ax.set_title(
        "RuBisCO large subunit (rbcL) on a shared ~234 kb megaplasmid in three "
        "Site-60 Allorhizobium genomes",
        fontsize=11.5, fontweight="bold", pad=12,
    )
    for sp in ["top", "right", "left"]:
        ax.spines[sp].set_visible(False)

    legend_items = [
        Patch(facecolor=RBCL_COLOR, edgecolor="black", label="rbcL (RuBisCO large subunit)"),
        Patch(facecolor=HYD_COLOR, label="[NiFe]-hydrogenase cluster"),
        Patch(facecolor=OTHER_ANNOT, label="other annotated CDS"),
        Patch(facecolor=HYPOTH, label="hypothetical CDS"),
    ]
    ax.legend(handles=legend_items, loc="lower right", fontsize=8.5,
              frameon=False, ncol=1, bbox_to_anchor=(1.0, 0.0))

    # ---- inset: chromosome vs plasmid rbcL count across catalog ----
    chrom = 14
    plasmid = 4
    bars = ax_in.bar(
        [0, 1], [chrom, plasmid],
        color=[OI["grey"], RBCL_COLOR], edgecolor="black", linewidth=0.7,
        width=0.62,
    )
    for b, v, sub in zip(bars, [chrom, plasmid], ["", "all Site 60"]):
        ax_in.text(b.get_x() + b.get_width() / 2, v + 0.3, str(v),
                   ha="center", va="bottom", fontsize=11, fontweight="bold")
    ax_in.text(1, -1.9, "all 4\nSite 60", ha="center", va="top",
               fontsize=8.5, color=RBCL_COLOR)
    ax_in.set_xticks([0, 1])
    ax_in.set_xticklabels(["chromosome", "plasmid"], fontsize=9.5)
    ax_in.set_ylabel("rbcL gene copies in catalog", fontsize=9.5)
    ax_in.set_ylim(0, 16)
    ax_in.set_title("rbcL location\n(16 genomes, 211-genome catalog)",
                    fontsize=9.5, fontweight="bold")
    for sp in ["top", "right"]:
        ax_in.spines[sp].set_visible(False)
    ax_in.tick_params(labelsize=9)

    # ---- zoom panel: rbcL + hydrogenase neighbourhood (MR60-2) ----
    rows0 = track_data[0][2]
    rbcl_s0 = track_data[0][3]
    win = 9000  # +/- bp around rbcL start for the zoom
    yz = 0.0
    ax_zoom.plot([-win / 1000, win / 1000], [yz, yz], color="#cccccc", lw=1.2,
                 zorder=1)
    name_map = {
        "ribulose bisphosphate carboxylase large chain, n-terminal domain": "rbcL",
        "ni,fe-hydrogenase i large subunit": "hyaB",
        "nickel-dependent hydrogenase": "hyd",
        "ni,fe-hydrogenase i cytochrome b subunit": "hyaC",
        "hydrogenase expression/formation protein": "hypX",
        "hydrogenase/urease accessory protein hupe": "hupE",
        "pca operon transcription factor pcaq": "pcaQ",
    }
    for r in rows0:
        s = int(r["start"]); e = int(r["end"]); strand = int(r["strand"])
        rel_s = s - rbcl_s0
        if rel_s < -win or rel_s > win:
            continue
        cat, _ = classify(r)
        x0 = (s - rbcl_s0) / 1000.0
        x1 = (e - rbcl_s0) / 1000.0
        if cat == "rbcl":
            col = RBCL_COLOR
        elif cat == "hyd":
            col = HYD_COLOR
        elif cat == "annot":
            col = OTHER_ANNOT
        else:
            col = HYPOTH
        length = x1 - x0
        if strand >= 0:
            xstart, dx = x0, length
        else:
            xstart, dx = x1, -length
        ax_zoom.add_patch(
            FancyArrow(
                xstart, yz, dx, 0, width=0.30, head_width=0.5,
                head_length=min(abs(length) * 0.55, 0.35),
                length_includes_head=True, color=col,
                edgecolor="black", linewidth=0.5, zorder=5,
            )
        )
        desc = (r.get("annotation_description") or "").lower()
        lbl = name_map.get(desc)
        if lbl:
            ax_zoom.text((x0 + x1) / 2, yz + 0.38, lbl, ha="center",
                         va="bottom", fontsize=8.5,
                         fontstyle="italic",
                         fontweight="bold" if cat == "rbcl" else "normal",
                         color=RBCL_COLOR if cat == "rbcl" else "black")
    ax_zoom.set_xlim(-win / 1000 - 0.5, win / 1000 + 0.5)
    ax_zoom.set_ylim(-1.0, 1.2)
    ax_zoom.set_yticks([])
    ax_zoom.set_xlabel("position relative to rbcL start (kb)  -  MR60-2 megaplasmid",
                       fontsize=9.5)
    ax_zoom.set_title(
        "rbcL co-localises with a [NiFe]-hydrogenase cluster on the megaplasmid",
        fontsize=10.5, fontweight="bold", pad=8,
    )
    for sp in ["top", "right", "left"]:
        ax_zoom.spines[sp].set_visible(False)
    # connector note from main panel to zoom
    ax_zoom.axvspan(-0.05, 0.05, color=RBCL_COLOR, alpha=0.12, zorder=0)

    out_png = os.path.join(HERE, "fig1_rubisco_megaplasmid_synteny.png")
    out_pdf = os.path.join(HERE, "fig1_rubisco_megaplasmid_synteny.pdf")
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_pdf, bbox_inches="tight")
    print("wrote", out_png)
    print("wrote", out_pdf)


if __name__ == "__main__":
    main()
