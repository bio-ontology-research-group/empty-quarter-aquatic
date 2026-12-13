#!/usr/bin/env python3
"""
Generate and clean all figures for the Empty Quarter aquatic culturomics manuscript.

Data-driven figures generated directly from tables in this repository:
  - Fig. 3c (122-SGC class & habitat breakdown): from drep-clusters.csv, drep-representatives.csv,
    genome-metadata.tsv, and cleaned crosswalk.tsv
  - Fig. 6 (phylogenetic trait conservation + Site 59 genus-core matrix): fig6_phylo_pangenome.pdf/.png
  - Fig. 7 (sulfur BV-BRC subsystem prevalence, 4 sections): fig7_sulfur.pdf/.png
  - Fig. 9 (234-kb Allorhizobium replicon synteny/map + Site 60 SMETANA network & MRO):
    fig9_plasmid_crossfeeding.pdf/.png
  - Fig. S1 (environmental chemistry, grouped C/N, 5 WDXRF solid samples): figS2_chemistry.pdf/.png
  - Fig. S5 (GTDB R226 fastANI distribution & match categories): figS5_endemicity.pdf/.png
  - Fig. S6 (genus-level BGC heatmap + right-hand site-provenance bar): figS6_genus_bgc.pdf/.png
  - Fig. S8b (anti-phage defense density, CRISPR-Cas prevalence, top-14 families):
    analyses-ibex/figures/FigB_mobilome_contrast.pdf/.png
  - Fig. S9 (genus-level sulfur subsystem dot plot, size=count, color=prevalence):
    figS9_genus_sulfur.pdf/.png

PowerPoint-derived panels (when source/tiannyu-2026-10-18/EQ paper main figures.pptx is present):
  - Fig. S3 (workflow, Slide 1): text/clipping fixes & removal of dropped dark-matter bullet
  - Fig. 3 (phylogenomics, Slide 7): updated Fig. 3c embedded
  - Fig. 5 (subsystems, Slide 11 raw panels): composited without clipping of panels c & d
  - Fig. 8 (pathways, Slide 14 raw panels): cbbM / rbcL fix and clean a/b/c layout
"""

from __future__ import annotations

import collections
import csv
import io
import json
import os
import subprocess
import sys
import zipfile
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrow, Patch, Rectangle
import networkx as nx
import numpy as np
import openpyxl
import pandas as pd
from PIL import Image, ImageChops, ImageDraw, ImageFont

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "figures", "clean")
os.makedirs(OUT, exist_ok=True)
XLSX = os.path.join(ROOT, "Supplementary_Tables_S1_to_S15.xlsx")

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


def find_pptx() -> str | None:
    candidates = [
        os.path.join(ROOT, "source", "tiannyu-2026-10-18", "EQ paper main figures.pptx"),
        "/home/leechuck/Documents/papers/empty-quarter-tiannyu/source/tiannyu-2026-10-18/EQ paper main figures.pptx",
    ]
    for c in candidates:
        if os.path.exists(c):
            return c
    return None


def load_font(size: int, bold: bool = False, italic: bool = False):
    if bold and italic:
        names = ["LiberationSans-BoldItalic.ttf", "DejaVuSans-BoldOblique.ttf"]
    elif bold:
        names = ["LiberationSans-Bold.ttf", "DejaVuSans-Bold.ttf"]
    elif italic:
        names = ["LiberationSans-Italic.ttf", "DejaVuSans-Oblique.ttf"]
    else:
        names = ["LiberationSans-Regular.ttf", "DejaVuSans.ttf"]
    dirs = ["/usr/share/fonts/truetype/liberation", "/usr/share/fonts/truetype/dejavu"]
    for d in dirs:
        for n in names:
            p = os.path.join(d, n)
            if os.path.exists(p):
                return ImageFont.truetype(p, size)
    return ImageFont.load_default()


def generate_fig3c_122sgc() -> bytes:
    """Regenerate Fig. 3c programmatically from dRep clusters/representatives, genome-metadata, and cleaned crosswalk."""
    ev = os.path.join(ROOT, "provenance", "evidence")
    with open(os.path.join(ev, "crosswalk.tsv")) as f:
        cw = {r["catalog_key"]: r for r in csv.DictReader(f, delimiter="\t")}
    with open(os.path.join(ev, "genome-metadata.tsv")) as f:
        meta = {r["GenomeID"]: r for r in csv.DictReader(f, delimiter="\t")}
    with open(os.path.join(ev, "drep-clusters.csv")) as f:
        cl_rows = list(csv.DictReader(f))
    with open(os.path.join(ev, "drep-representatives.csv")) as f:
        w_rows = list(csv.DictReader(f))

    clusters = defaultdict(list)
    for r in cl_rows:
        clusters[r["secondary_cluster"]].append(cw[r["genome"].removesuffix(".fa")])
    winners = {r["cluster"]: cw[r["genome"].removesuffix(".fa")] for r in w_rows}
    assert len(clusters) == len(winners) == 122

    cls_counts = defaultdict(lambda: collections.Counter())
    hab_counts = defaultdict(lambda: collections.Counter())
    for cid, w in winners.items():
        prov = "+".join(sorted({x["source"] for x in clusters[cid]}))
        gtdb = meta[w["genome"]]["GTDB classification"]
        cls = next(x[3:] for x in gtdb.split(";") if x.startswith("c__"))
        cls_counts[cls][prov] += 1
        hab_counts[(w["site"], w["microhabitat"])][prov] += 1

    cls_order = [
        "Gammaproteobacteria", "Bacilli", "Alphaproteobacteria",
        "Bacteroidia", "Actinomycetes", "Bradymonadia", "Rhodothermia",
    ]
    classes = [
        (c, cls_counts[c]["MAG+WGS"], cls_counts[c]["MAG"], cls_counts[c]["WGS"])
        for c in cls_order
    ]

    hab_map = [
        ("Site 60_BF", ("S60", "biofilm")),
        ("Site 60_Sed", ("S60", "sediment")),
        ("Site 60_SW", ("S60", "surfacewater")),
        ("Site 59_Soil", ("S59", "soil")),
        ("Site 59_Sed", ("S59", "sediment")),
        ("Site 59_SW", ("S59", "surfacewater")),
    ]
    habitats = [
        (lbl, hab_counts[k]["MAG+WGS"], hab_counts[k]["MAG"], hab_counts[k]["WGS"])
        for lbl, k in hab_map
    ]
    assert sum(r[1] + r[2] + r[3] for r in classes) == 122
    assert sum(r[1] + r[2] + r[3] for r in habitats) == 122
    assert [r[1] + r[2] + r[3] for r in habitats] == [30, 17, 4, 27, 35, 9], habitats

    c_both = "#E09F73"
    c_mag = "#7B6F99"
    c_wgs = "#7BA4C2"
    c_grey = "#CECECE"

    fig = plt.figure(figsize=(6.5, 6.8), dpi=300)
    gs = fig.add_gridspec(
        2, 2, width_ratios=[3.6, 1.15], height_ratios=[7, 6],
        wspace=0.08, hspace=0.25, left=0.29, right=0.96, top=0.90, bottom=0.06
    )

    def draw_block(ax_stack, ax_tot, rows, ylabel):
        n = len(rows)
        y = np.arange(n)[::-1]
        labels = [r[0] for r in rows]
        both = np.array([r[1] for r in rows], dtype=float)
        mag = np.array([r[2] for r in rows], dtype=float)
        wgs = np.array([r[3] for r in rows], dtype=float)
        tot = both + mag + wgs
        p_both = both / tot * 100.0
        p_mag = mag / tot * 100.0
        p_wgs = wgs / tot * 100.0
        pct_122 = tot / 122.0 * 100.0

        h = 0.74
        ax_stack.barh(y, p_both, height=h, color=c_both, edgecolor="#333333", linewidth=0.6)
        ax_stack.barh(y, p_mag, left=p_both, height=h, color=c_mag, edgecolor="#333333", linewidth=0.6)
        ax_stack.barh(y, p_wgs, left=p_both + p_mag, height=h, color=c_wgs, edgecolor="#333333", linewidth=0.6)

        ax_stack.set_yticks(y)
        ax_stack.set_yticklabels(labels, fontsize=9.5)
        ax_stack.set_xlim(0, 102)
        ax_stack.set_ylim(-0.6, n - 0.4)
        ax_stack.set_xticks([0, 25, 50, 75, 100])
        ax_stack.set_xticklabels(["0%", "25%", "50%", "75%", "100%"], fontsize=8.0)
        ax_stack.set_ylabel(ylabel, fontsize=10.5, labelpad=8)
        ax_stack.grid(axis="x", color="#eeeeee", zorder=0, linewidth=0.5)
        ax_stack.set_axisbelow(True)

        ax_tot.barh(y, pct_122, height=h, color=c_grey, edgecolor="#666666", linewidth=0.6)
        for yi, pv in zip(y, pct_122):
            ax_tot.text(pv + 0.8, yi, f"{pv:.1f}", va="center", ha="left", fontsize=7.8, color="#111111")
        ax_tot.set_xlim(0, 44)
        ax_tot.set_ylim(-0.6, n - 0.4)
        ax_tot.axis("off")

    draw_block(fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), classes, "Taxonomy (Class)")
    draw_block(fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1]), habitats, "Habitats")

    leg_handles = [
        Patch(facecolor=c_wgs, edgecolor="#333333", linewidth=0.6, label="WGS"),
        Patch(facecolor=c_mag, edgecolor="#333333", linewidth=0.6, label="MAG"),
        Patch(facecolor=c_both, edgecolor="#333333", linewidth=0.6, label="Both WGS and MAG"),
    ]
    fig.legend(
        handles=leg_handles, loc="upper center", bbox_to_anchor=(0.60, 0.985),
        ncol=3, frameon=False, fontsize=8.5, handlelength=1.5, handleheight=1.5
    )

    buf = io.BytesIO()
    fig.savefig(buf, format="PNG", dpi=300)
    plt.close(fig)
    out_bytes = buf.getvalue()
    with open(os.path.join(OUT, "fig3c_122sgc.png"), "wb") as f:
        f.write(out_bytes)
    print("Saved fig3c_122sgc.png")
    return out_bytes


def build_fig5_subsystems(pptx_path: str) -> None:
    """Composite Fig. 5 from raw Slide 11 panels with zero clipping in Panels c and d."""
    with zipfile.ZipFile(pptx_path) as z:
        img_a = Image.open(io.BytesIO(z.read("ppt/media/image67.png"))).convert("RGB")
        img_b = Image.open(io.BytesIO(z.read("ppt/media/image68.png"))).convert("RGB")
        img_c = Image.open(io.BytesIO(z.read("ppt/media/image65.png"))).convert("RGB")
        img_d = Image.open(io.BytesIO(z.read("ppt/media/image66.png"))).convert("RGB")

    # Fix slight header overlap in Panel c ('Cell envelope & defense' touching 'Envelope')
    # Crop header region of Cell envelope & defense (x=3950..4650, y=55..235) and shift up by 38 px
    c_arr = np.array(img_c)
    # Create clean top padding of 70 px on img_c
    pad_top = 70
    c_new = Image.new("RGB", (img_c.width, img_c.height + pad_top), (255, 255, 255))
    c_new.paste(img_c, (0, pad_top))
    # White-out the overlapping bold 'Cell envelope & / defense' (above 'Envelope') and re-draw cleanly higher
    draw_c = ImageDraw.Draw(c_new)
    # Pink horizontal border sits at y=307; 'General Defense' ends at x=4087
    draw_c.rectangle([4092, 40, 4765, 306], fill=(255, 255, 255))
    f_super = load_font(56, bold=True)
    f_sub = load_font(40, bold=False)
    draw_c.text((4425, 92), "Cell envelope & defense", fill=(0, 0, 0), font=f_super, anchor="mm")
    draw_c.text((4275, 212), "Envelope", fill=(0, 0, 0), font=f_sub, anchor="mm")
    draw_c.text((4275, 260), "Integrity", fill=(0, 0, 0), font=f_sub, anchor="mm")
    draw_c.text((4625, 212), "Surface", fill=(0, 0, 0), font=f_sub, anchor="mm")
    draw_c.text((4625, 260), "Adhesion", fill=(0, 0, 0), font=f_sub, anchor="mm")
    img_c = c_new

    # Fix right-edge clipping of 'catabolism' on Panel d (pad right by 160 px and redraw 'catabolism' cleanly)
    pad_r = 160
    d_new = Image.new("RGB", (img_d.width + pad_r, img_d.height), (255, 255, 255))
    d_new.paste(img_d, (0, 0))
    # Erase the clipped 'catabolis' word near bottom-right and render clean unclipped 'catabolism' at 60 deg
    draw_d = ImageDraw.Draw(d_new)
    # Find angle and replace clipped 'catabolism' (x ~ 4065..4200, y ~ 1570..1860)
    # Mask polygon covering only the clipped 'catabolism' text along the rightmost column
    poly = [(4075, 1855), (4205, 1610), (4290, 1650), (4155, 1900)]
    draw_d.polygon(poly, fill=(255, 255, 255))
    f_lbl = load_font(56, bold=False)
    txt_img = Image.new("RGBA", (420, 90), (255, 255, 255, 0))
    ImageDraw.Draw(txt_img).text((10, 10), "catabolism", fill=(0, 0, 0, 255), font=f_lbl)
    rot = txt_img.rotate(60, expand=True, resample=Image.BICUBIC)
    d_new.paste(rot, (4035, 1525), rot)
    img_d = d_new

    # Trim whitespace tightly on each panel before compositing
    def trim(im, pad=20):
        bg = Image.new("RGB", im.size, (255, 255, 255))
        bbox = ImageChops.difference(im, bg).getbbox()
        if not bbox:
            return im
        return im.crop((
            max(0, bbox[0] - pad), max(0, bbox[1] - pad),
            min(im.width, bbox[2] + pad), min(im.height, bbox[3] + pad)
        ))

    img_a = trim(img_a, 20)
    img_b = trim(img_b, 20)
    img_c = trim(img_c, 25)
    img_d = trim(img_d, 25)

    # Scale left column (a, b) to width 2000 px, right column (c, d) to width 3200 px
    def scale_w(im, target_w):
        h = int(round(im.height * target_w / im.width))
        return im.resize((target_w, h), Image.LANCZOS)

    w_left, w_right = 2000, 3200
    a_s = scale_w(img_a, w_left)
    b_s = scale_w(img_b, w_left)
    c_s = scale_w(img_c, w_right)
    d_s = scale_w(img_d, w_right)

    margin_x, margin_y, gap_x, gap_y = 110, 80, 170, 110
    h_left = a_s.height + gap_y + b_s.height
    h_right = c_s.height + gap_y + d_s.height
    total_w = margin_x * 2 + w_left + gap_x + w_right
    total_h = margin_y * 2 + max(h_left, h_right)

    canvas = Image.new("RGB", (total_w, total_h), (255, 255, 255))
    x_l = margin_x
    x_r = margin_x + w_left + gap_x
    y_a = margin_y
    y_b = margin_y + a_s.height + gap_y
    y_c = margin_y
    y_d = margin_y + c_s.height + gap_y

    canvas.paste(a_s, (x_l, y_a))
    canvas.paste(b_s, (x_l, y_b))
    canvas.paste(c_s, (x_r, y_c))
    canvas.paste(d_s, (x_r, y_d))

    draw = ImageDraw.Draw(canvas)
    f_pan = load_font(96, bold=True)
    draw.text((x_l - 75, y_a - 20), "a", fill=(0, 0, 0), font=f_pan)
    draw.text((x_l - 75, y_b - 20), "b", fill=(0, 0, 0), font=f_pan)
    draw.text((x_r - 80, y_c - 20), "c", fill=(0, 0, 0), font=f_pan)
    draw.text((x_r - 80, y_d - 20), "d", fill=(0, 0, 0), font=f_pan)

    out_png = os.path.join(OUT, "fig5_subsystems.png")
    canvas.save(out_png, dpi=(350, 350))
    print(f"Saved {out_png} ({canvas.size})")


def build_fig8_pathways(pptx_path: str) -> None:
    """Composite Fig. 8 from raw Slide 14 panels with cbbM / rbcL fix and clean a, b, c panel labels."""
    with zipfile.ZipFile(pptx_path) as z:
        img_a = Image.open(io.BytesIO(z.read("ppt/media/image71.png"))).convert("RGB")
        img_b = Image.open(io.BytesIO(z.read("ppt/media/image72.png"))).convert("RGB")
        img_c = Image.open(io.BytesIO(z.read("ppt/media/image73.png"))).convert("RGB")

    # Patch 'rbcL / rbcS' -> 'cbbM / rbcL' inside img_c (1086 x 1448)
    # In img_c, the Site 60 Carbon fixation box arrow label 'rbcL / rbcS' sits near x=275..375, y=876..900
    # Verify coordinates precisely by locating non-white pixels in that box
    arr = np.array(img_c)
    # White-out box around 'rbcL / rbcS' above '(RuBisCO)'
    draw_c = ImageDraw.Draw(img_c)
    draw_c.rectangle([280, 876, 376, 899], fill=(255, 255, 255))
    f_it = load_font(16, italic=True)
    draw_c.text((328, 888), "cbbM / rbcL", fill=(15, 15, 15), font=f_it, anchor="mm")

    def trim(im, pad=18):
        bg = Image.new("RGB", im.size, (255, 255, 255))
        bbox = ImageChops.difference(im, bg).getbbox()
        if not bbox:
            return im
        return im.crop((
            max(0, bbox[0] - pad), max(0, bbox[1] - pad),
            min(im.width, bbox[2] + pad), min(im.height, bbox[3] + pad)
        ))

    img_a = trim(img_a, 20)
    img_b = trim(img_b, 20)
    img_c = trim(img_c, 18)

    w_left = 2600
    a_s = img_a.resize((w_left, int(round(img_a.height * w_left / img_a.width))), Image.LANCZOS)
    b_s = img_b.resize((w_left, int(round(img_b.height * w_left / img_b.width))), Image.LANCZOS)

    gap_y = 90
    h_left = a_s.height + gap_y + b_s.height
    w_right = int(round(img_c.width * h_left / img_c.height))
    c_s = img_c.resize((w_right, h_left), Image.LANCZOS)

    margin_x, margin_y, gap_x = 100, 70, 150
    canvas = Image.new("RGB", (margin_x * 2 + w_left + gap_x + w_right, margin_y * 2 + h_left), (255, 255, 255))
    x_l = margin_x
    x_r = margin_x + w_left + gap_x
    canvas.paste(a_s, (x_l, margin_y))
    canvas.paste(b_s, (x_l, margin_y + a_s.height + gap_y))
    canvas.paste(c_s, (x_r, margin_y))

    draw = ImageDraw.Draw(canvas)
    f_pan = load_font(92, bold=True)
    draw.text((x_l - 75, margin_y - 10), "a", fill=(0, 0, 0), font=f_pan)
    draw.text((x_l - 75, margin_y + a_s.height + gap_y - 10), "b", fill=(0, 0, 0), font=f_pan)
    draw.text((x_r - 85, margin_y - 10), "c", fill=(0, 0, 0), font=f_pan)

    out_png = os.path.join(OUT, "fig8_pathways.png")
    canvas.save(out_png, dpi=(350, 350))
    print(f"Saved {out_png} ({canvas.size})")


def generate_fig7_sulfur() -> None:
    """Regenerate Fig. 7 directly from Table S10 with all 4 sulfur functional categories (including Cysteine synthesis)."""
    s10 = pd.read_excel(XLSX, sheet_name="Table S10", header=2)
    s59 = s10[s10["site_norm"] == "Site59"]
    s60 = s10[s10["site_norm"] == "Site60"]
    assert len(s59) == 131 and len(s60) == 80

    sections = [
        ("Core sulfur assimilation &\namino-acid synthesis", "#edf5f0", [
            ("Cysteine synthesis", "Cysteine synthesis"),
            ("Methionine Salvage", "Methionine salvage"),
        ]),
        ("Organic sulfur scavenging\n& transport", "#eef3fa", [
            ("Bacterial pathways for dimethylsulfoniopropionate and acrylate catabolism", "DMSP / acrylate catabolism"),
            ("Taurine and alkanesulfonate utilization as sulfur sources", "Taurine / alkanesulfonate utilization"),
            ("Sulfur transport related cluster", "Sulfur transport"),
        ]),
        ("Intracellular sulfur transfer\n& amino-acid handling", "#f7f2ec", [
            ("S-methylmethionine", "S-methylmethionine"),
            ("Sulfur transfer pathway CsdAEL", "Sulfur transfer CsdAEL"),
            ("Adaptation to d-cysteine", "D-cysteine adaptation"),
            ("Cysteine dioxygenase containing cluster 1", "Cysteine dioxygenase"),
        ]),
        ("Inorganic sulfur oxidation\n& redox turnover", "#faf0ee", [
            ("Sox thiosulfate oxidation system", "Sox thiosulfate oxidation"),
            ("Tetrathionate respiration", "Tetrathionate respiration"),
            ("Sulfhydrogenase", "Sulfhydrogenase"),
            ("Sulfate assimilation related cluster", "Sulfate assimilation"),
            ("Adenylylsulfate reductase", "Adenylylsulfate reductase"),
            ("Anaerobic dimethyl sulfoxide reductase (EC 1.8.5.3)", "Anaerobic DMSO reductase"),
            ("Sulfate reduction-associated complexes", "Sulfate reduction complexes"),
        ]),
    ]

    rows = []
    sec_spans = []
    cursor = 0
    for sec_title, bg_col, items in sections:
        start = cursor
        for col_name, label in items:
            p59 = (pd.to_numeric(s59[col_name], errors="coerce").fillna(0) > 0).mean() * 100.0
            p60 = (pd.to_numeric(s60[col_name], errors="coerce").fillna(0) > 0).mean() * 100.0
            rows.append((label, p59, p60, p60 - p59))
            cursor += 1
        sec_spans.append((sec_title, bg_col, start, cursor - 1))

    n = len(rows)
    y_pos = np.arange(n)[::-1]

    fig, ax = plt.subplots(figsize=(10.8, 7.2))
    for sec_title, bg_col, s_idx, e_idx in sec_spans:
        y_hi = y_pos[s_idx] + 0.5
        y_lo = y_pos[e_idx] - 0.5
        ax.axhspan(y_lo, y_hi, facecolor=bg_col, zorder=0)
        if e_idx < n - 1:
            ax.axhline(y_lo, color="#cccccc", lw=0.8, zorder=1)
        ax.text(122.0, (y_hi + y_lo) / 2.0, sec_title, ha="right", va="center",
                fontsize=8.6, fontweight="bold", color="#222222", zorder=3)

    for yi, (label, p59, p60, diff) in zip(y_pos, rows):
        ax.plot([p59, p60], [yi, yi], color="#9aa0a6", lw=2.2, zorder=2)
        ax.scatter([p59], [yi], color=OI["blue"], s=68, edgecolor="white", linewidth=0.6, zorder=4)
        ax.scatter([p60], [yi], color=OI["vermillion"], s=68, edgecolor="white", linewidth=0.6, zorder=5)
        x_txt = max(p59, p60) + 1.6
        sign = "+" if diff >= 0 else ""
        ax.text(x_txt, yi, f"{sign}{diff:.1f}", va="center", ha="left", fontsize=8.4, color="#333333")

    ax.set_yticks(y_pos)
    ax.set_yticklabels([r[0] for r in rows], fontsize=9.4)
    ax.set_xlim(-2.0, 125.0)
    ax.set_ylim(-0.6, n - 0.4)
    ax.set_xlabel("Genomes encoding BV-BRC subsystem (%)", fontsize=10.2)
    ax.set_xticks([0, 20, 40, 60, 80, 100])
    ax.grid(axis="x", color="#dddddd", lw=0.6, zorder=1)
    ax.set_axisbelow(True)
    for sp in ["top", "right"]:
        ax.spines[sp].set_visible(False)

    leg = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=OI["blue"], markersize=8, label="Site 59 (n = 131)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=OI["vermillion"], markersize=8, label="Site 60 (n = 80)"),
    ]
    ax.legend(handles=leg, loc="lower right", bbox_to_anchor=(0.985, 0.02), frameon=True,
              facecolor="white", framealpha=0.92, edgecolor="#cccccc", fontsize=9.0,
              title=r"$\Delta$ = Site 60 $-$ Site 59 (%)", title_fontsize=8.2)

    out_pdf = os.path.join(OUT, "fig7_sulfur.pdf")
    out_png = os.path.join(OUT, "fig7_sulfur.png")
    fig.savefig(out_pdf, bbox_inches="tight")
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved", out_png)


def generate_figS1_chemistry() -> None:
    """Regenerate Fig. S1 (figS2_chemistry.png/.pdf) cleanly from Tables S2 and S3."""
    wb = openpyxl.load_workbook(XLSX, data_only=True)
    ws2 = wb["Table S2"]
    # Parse Table S2 (water samples)
    w_samples = ["59-MR-WR1", "59-MR-WR2", "60-MR-WR1"]
    s2 = {}
    for r in range(4, ws2.max_row + 1):
        param = ws2.cell(r, 1).value
        if not param:
            continue
        vals = []
        for c in (3, 4, 5):
            v = ws2.cell(r, c).value
            try:
                vals.append(float(v))
            except (TypeError, ValueError):
                vals.append(0.0)
        s2[str(param).strip()] = vals

    # Parse Table S3 (solid samples, including 59-MR-SR1-crystal and 60-MR-MD1)
    ws3 = wb["Table S3"]
    sol_headers = [str(ws3.cell(3, c).value).strip() for c in range(3, 8)]
    s3 = {}
    for r in range(4, ws3.max_row + 1):
        param = ws3.cell(r, 1).value
        if not param:
            continue
        vals = {}
        for idx, sh in enumerate(sol_headers):
            v = ws3.cell(r, 3 + idx).value
            try:
                vals[sh] = float(v)
            except (TypeError, ValueError):
                vals[sh] = 0.0
        s3[str(param).strip()] = vals

    def get_s2(*keys):
        for k in keys:
            for rk, rv in s2.items():
                if rk.lower() == k.lower():
                    return rv
        for k in keys:
            for rk, rv in s2.items():
                if k.lower() in rk.lower():
                    return rv
        raise KeyError(f"Table S2 missing {keys}; available: {list(s2.keys())}")

    def get_s3(elem):
        for rk, rv in s3.items():
            if rk.lower() == elem.lower() or rk.split()[0].lower() == elem.lower():
                return rv
        raise KeyError(f"Table S3 missing {elem}; available: {list(s3.keys())}")

    fig = plt.figure(figsize=(14.2, 8.6))
    gs_top = gridspec.GridSpec(1, 4, figure=fig, wspace=0.45, left=0.06, right=0.97, top=0.94, bottom=0.62)
    gs_bot = gridspec.GridSpec(1, 4, figure=fig, width_ratios=[1.15, 1.35, 1.45, 1.45],
                               wspace=0.42, left=0.06, right=0.97, top=0.50, bottom=0.11)

    x_w = np.arange(3)
    # --- Panel a: 4 surface-water physicochemical plots ---
    panels_a = [
        ("pH", get_s2("pH"), (7.2, 8.4), OI["vermillion"], "o"),
        ("Alkalinity (mg/L CaCO$_3$)", get_s2("Alkalinity"), (50, 210), OI["green"], "o"),
        ("Turbidity (NTU)", get_s2("Turbidity"), (-5, 125), OI["blue"], "o"),
        ("Conductivity (mS/cm)", get_s2("Conductivity"), (-10, 255), OI["purple"], "^"),
    ]
    for i, (ylabel, vals, ylim, col, mk) in enumerate(panels_a):
        ax = fig.add_subplot(gs_top[0, i])
        ax.scatter(x_w, vals, color=col, s=70, marker=mk, zorder=4)
        for xi, vi in zip(x_w, vals):
            ax.text(xi, vi + (ylim[1] - ylim[0]) * 0.045, f"{vi:.2f}" if vi < 20 else f"{vi:.1f}",
                    ha="center", va="bottom", fontsize=7.6, color="#222222")
        ax.set_xticks(x_w)
        ax.set_xticklabels(w_samples, fontsize=8.2, rotation=32, ha="right")
        ax.set_xlim(-0.5, 2.5)
        ax.set_ylim(*ylim)
        ax.set_ylabel(ylabel, fontsize=8.8)
        ax.grid(axis="y", color="#e6e6e6", lw=0.6)
        ax.set_axisbelow(True)
        for sp in ["top", "right"]:
            ax.spines[sp].set_visible(False)
        if i == 0:
            ax.text(-0.34, 1.08, "a", transform=ax.transAxes, fontsize=13, fontweight="bold", va="top")

    # --- Panel b (left): Major dissolved ions stacked bar ---
    ax_b1 = fig.add_subplot(gs_bot[0, 0])
    ion_specs = [
        ("Cl$^-$", ["Cl"], OI["blue"]),
        ("Na$^+$", ["Na"], OI["green"]),
        ("SO$_4^{2-}$", ["SO₄²⁻", "SO4", "Sulfate"], OI["orange"]),
        ("Mg$^{2+}$", ["Mg"], OI["yellow"]),
        ("K$^+$", ["K"], OI["purple"]),
        ("Ca$^{2+}$", ["Ca"], OI["grey"]),
    ]
    bottom = np.zeros(3)
    for lbl, ks, col in ion_specs:
        vals = np.array(get_s2(*ks)) / 1000.0  # g/L
        ax_b1.bar(x_w, vals, bottom=bottom, width=0.58, color=col, edgecolor="white", lw=0.4, label=lbl)
        bottom += vals
    ax_b1.set_xticks(x_w)
    ax_b1.set_xticklabels(w_samples, fontsize=8.0, rotation=32, ha="right")
    ax_b1.set_ylabel("Major dissolved ions (g/L)", fontsize=8.8)
    ax_b1.legend(loc="upper right", fontsize=7.4, frameon=True, framealpha=0.92, edgecolor="#cccccc")
    ax_b1.grid(axis="y", color="#e6e6e6", lw=0.6)
    ax_b1.set_axisbelow(True)
    for sp in ["top", "right"]:
        ax_b1.spines[sp].set_visible(False)
    ax_b1.text(-0.34, 1.08, "b", transform=ax_b1.transAxes, fontsize=13, fontweight="bold", va="top")

    # --- Panel b (right): Grouped (unstacked!) TC, IC, TOC, TN ---
    ax_b2 = fig.add_subplot(gs_bot[0, 1])
    cn_specs = [
        ("TOC", ["Non purged total carbon", "TOC", "Total organic carbon"], OI["green"]),
        ("IC", ["Inorganic Carbon", "IC"], OI["skyblue"]),
        ("TC", ["Total carbon", "TC"], OI["blue"]),
        ("TN", ["Total Nitrogen", "TN"], OI["vermillion"]),
    ]
    bw = 0.19
    for idx, (lbl, ks, col) in enumerate(cn_specs):
        vals = np.array(get_s2(*ks))
        offs = (idx - 1.5) * bw
        ax_b2.bar(x_w + offs, vals, width=bw, color=col, edgecolor="#333333", lw=0.4, label=lbl)
    ax_b2.set_xticks(x_w)
    ax_b2.set_xticklabels(w_samples, fontsize=8.0, rotation=32, ha="right")
    ax_b2.set_ylim(0, 235)
    ax_b2.set_ylabel("Dissolved C & N pools (mg/L)", fontsize=8.8)
    ax_b2.legend(loc="upper right", ncol=2, fontsize=7.4, frameon=True, framealpha=0.92, edgecolor="#cccccc")
    ax_b2.grid(axis="y", color="#e6e6e6", lw=0.6)
    ax_b2.set_axisbelow(True)
    for sp in ["top", "right"]:
        ax_b2.spines[sp].set_visible(False)

    # --- Panel c: Solid-phase WDXRF bubble plots across ALL 5 solid samples (including 60-MR-MD1 and 59-MR-SR1-crystal) ---
    sol_order = ["59-MR-MD1", "59-MR-MD2", "59-MR-SR1", "59-MR-SR1-crystal", "60-MR-MD1"]
    sol_short = ["59-MR-MD1", "59-MR-MD2", "59-MR-SR1", "59-MR-SR1-\ncrystal", "60-MR-MD1"]
    maj_elems = ["Si", "Ca", "Na", "Cl", "S", "Mg", "Al", "K", "Fe", "Ti"]
    tr_elems = ["Ba", "Sr", "P", "Zr", "Cr", "Mn", "Sc", "Cu", "Ni"]

    def draw_bubbles(ax, elems, scale, legend_vals, title, show_c=False):
        colors = plt.get_cmap("tab10")(np.linspace(0, 0.9, len(elems)))
        for yi, el in enumerate(elems[::-1]):
            row = get_s3(el)
            for xi, sname in enumerate(sol_order):
                v = row.get(sname, 0.0)
                if v > 0:
                    ax.scatter([xi], [yi], s=v * scale, color=colors[len(elems) - 1 - yi],
                               alpha=0.82, edgecolor="#333333", linewidth=0.5, zorder=4)
        ax.set_xticks(range(len(sol_order)))
        ax.set_xticklabels(sol_short, fontsize=7.6, rotation=32, ha="right")
        ax.set_yticks(range(len(elems)))
        ax.set_yticklabels(elems[::-1], fontsize=8.4)
        ax.set_xlim(-0.6, len(sol_order) - 0.4)
        ax.set_ylim(-0.7, len(elems) - 0.3)
        ax.grid(True, color="#eeeeee", lw=0.6, zorder=0)
        ax.set_axisbelow(True)
        ax.set_title(title, fontsize=9.0, fontweight="bold", pad=6)
        # Bubble size legend
        handles = [
            Line2D([0], [0], marker="o", color="w", markerfacecolor="#666666",
                   markersize=np.sqrt(lv * scale), label=f"{lv:g}")
            for lv in legend_vals
        ]
        ax.legend(handles=handles, title="g/kg", title_fontsize=7.6, fontsize=7.2,
                  loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=True,
                  edgecolor="#cccccc", labelspacing=1.35, borderpad=0.8, handletextpad=0.9)
        if show_c:
            ax.text(-0.28, 1.08, "c", transform=ax.transAxes, fontsize=13, fontweight="bold", va="top")

    ax_c1 = fig.add_subplot(gs_bot[0, 2])
    ax_c2 = fig.add_subplot(gs_bot[0, 3])
    draw_bubbles(ax_c1, maj_elems, scale=1.35, legend_vals=[20, 100, 250, 440], title="Major elements (WDXRF)", show_c=True)
    draw_bubbles(ax_c2, tr_elems, scale=320.0, legend_vals=[0.05, 0.2, 0.8, 1.5], title="Trace elements (WDXRF)", show_c=False)

    out_pdf = os.path.join(OUT, "figS2_chemistry.pdf")
    out_png = os.path.join(OUT, "figS2_chemistry.png")
    fig.savefig(out_pdf, bbox_inches="tight")
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved", out_png)


def generate_fig6_phylo_and_pangenome():
    """Regenerate Fig. 6: Phylogenetic trait test (a, b) + Site 59 strain pangenome matrix (c)."""
    stats_df = pd.read_csv(os.path.join(ROOT, "analyses-ibex", "12_phylo_trait", "stats_results_complete.tsv"), sep="\t")
    trait_labels = {
        "kdp_potassium": "Kdp K$^+$ pump",
        "ectoine": "Ectoine biosynthesis",
        "cysteate": "Cysteate degradation",
        "hyd_nife": "[NiFe]-hydrogenase",
        "t4ss_conj": "Conjugation / T4SS",
        "nir_denit": "Denitrification (nir)",
        "sox_thiosulf": "Sox thiosulfate ox.",
        "taurine_dox": "Taurine dioxygenase",
        "umuC_tls": "UmuCD translesion",
        "rubisco_cbb": "RuBisCO / CBB",
        "nif_nitrogenase": "Nitrogenase (nif)",
    }
    finite = pd.to_numeric(stats_df["phyloglm_p"], errors="coerce").dropna().sort_values()
    assert len(finite) == 11
    adjusted = np.minimum.accumulate((finite.values * len(finite) / np.arange(1, len(finite) + 1))[::-1])[::-1]
    stats_df["phyloglm_q"] = pd.Series(np.minimum(adjusted, 1.0), index=finite.index)

    src = os.path.join(ROOT, "analyses-ibex", "05_strain_pangenome", "genus_gene_presence_kofam.tsv")
    genera_info = [
        ("Salinivibrio", 12), ("Halomonas", 9), ("Vreelandella", 8), ("Idiomarina", 10), ("Marinobacter", 5),
    ]
    translesion = ["recA", "lexA", "dinB", "umuC", "umuD", "imuA", "imuB", "dnaE2"]
    ectoine = ["ectA", "ectB", "ectC"]
    row_genes = translesion + ectoine
    row_labels = {
        "recA": "recA", "lexA": "lexA", "dinB": "dinB (Pol IV)", "umuC": "umuC (Pol V)",
        "umuD": "umuD (Pol V)", "imuA": "imuA", "imuB": "imuB", "dnaE2": "dnaE2",
        "ectA": "ectA", "ectB": "ectB", "ectC": "ectC",
    }
    data = defaultdict(dict)
    with open(src) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            data[r["genus"]][r["gene"]] = float(r["fraction"])
    M = np.array([[data[g].get(gene, 0.0) for g, _ in genera_info] for gene in row_genes])

    fig = plt.figure(figsize=(14.5, 5.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 1.15, 1.45], wspace=0.42, left=0.12, right=0.95, top=0.88, bottom=0.16)
    ax_a, ax_b, ax_c = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 2])

    glm_Order = ["kdp_potassium", "ectoine", "cysteate", "hyd_nife", "t4ss_conj", "nir_denit", "sox_thiosulf", "taurine_dox"]
    sub_a = stats_df.set_index("trait").loc[glm_Order[::-1]]
    ya = np.arange(len(glm_Order))
    p_ord = -np.log10(sub_a["glm_p"].astype(float).values)
    p_phy = -np.log10(sub_a["phyloglm_q"].astype(float).values)
    for idx in range(len(glm_Order)):
        ax_a.plot([p_phy[idx], p_ord[idx]], [ya[idx], ya[idx]], color="#888c94", lw=1.8, zorder=2)
        ax_a.scatter([p_ord[idx]], [ya[idx]], color="#2b2d30", s=58, zorder=4)
        ax_a.scatter([p_phy[idx]], [ya[idx]], facecolor="white", edgecolor="#888c94", s=58, linewidth=2.0, zorder=5)
    sig_x = -np.log10(0.05)
    ax_a.axvline(sig_x, color="#444444", ls="--", lw=1.0, zorder=1)
    ax_a.text(sig_x + 0.12, 0.35, "p or q = 0.05", fontsize=8.0, color="#444444", va="bottom", ha="left")
    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([trait_labels[t] for t in sub_a.index], fontsize=9.0)
    ax_a.set_xlabel(r"Site effect ($-\log_{10}$ p or q)", fontsize=9.5)
    ax_a.set_xlim(-0.35, 8.0)
    ax_a.set_ylim(-0.6, len(glm_Order) - 0.3)
    ax_a.set_title("Site effect under phylogenetic correction", fontsize=10.2, fontweight="bold", pad=10)
    for sp in ["top", "right"]:
        ax_a.spines[sp].set_visible(False)
    ax_a.legend(
        handles=[
            Line2D([0], [0], marker="o", color="w", markerfacecolor="#2b2d30", markersize=7, label="Ordinary GLM"),
            Line2D([0], [0], marker="o", color="w", markerfacecolor="white", markeredgecolor="#888c94", markeredgewidth=1.8, markersize=7, label="Phylogenetic GLM (BH q)"),
        ],
        loc="lower right", frameon=True, framealpha=0.9, edgecolor="none", fontsize=8.0,
    )
    ax_a.text(-0.26, 1.05, "a", transform=ax_a.transAxes, fontsize=13, fontweight="bold", va="top")

    d_order = ["t4ss_conj", "nir_denit", "hyd_nife", "cysteate", "sox_thiosulf", "kdp_potassium", "ectoine", "taurine_dox", "umuC_tls", "rubisco_cbb", "nif_nitrogenase"]
    sub_b = stats_df.set_index("trait").loc[d_order[::-1]]
    yb = np.arange(len(d_order))
    d_vals = sub_b["D"].astype(float).values
    b_cols = ["#c82333" if t == "t4ss_conj" else "#9499a1" for t in sub_b.index]
    ax_b.barh(yb, d_vals, color=b_cols, height=0.68, zorder=3)
    ax_b.axvline(0.0, color="#222222", lw=0.9, zorder=2)
    ax_b.axvline(1.0, color="#666666", ls=":", lw=1.0, zorder=2)
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([trait_labels[t] for t in sub_b.index], fontsize=8.8)
    ax_b.set_xlabel("Fritz-Purvis dispersion ($D$)", fontsize=9.5)
    ax_b.set_xlim(-1.7, 1.25)
    ax_b.set_ylim(-0.7, len(d_order) + 0.1)
    ax_b.text(0.0, len(d_order) - 0.15, "Brownian\n(clustered)", fontsize=7.5, ha="center", va="bottom", color="#444444")
    ax_b.text(1.0, len(d_order) - 0.15, "Random\n(dispersed)", fontsize=7.5, ha="center", va="bottom", color="#444444")
    ax_b.set_title("Phylogenetic dispersion of traits", fontsize=10.2, fontweight="bold", pad=18)
    for sp in ["top", "right"]:
        ax_b.spines[sp].set_visible(False)
    ax_b.text(-0.26, 1.05, "b", transform=ax_b.transAxes, fontsize=13, fontweight="bold", va="top")

    im = ax_c.imshow(M, aspect="auto", cmap=plt.get_cmap("cividis"), norm=Normalize(vmin=0, vmax=1))
    for i in range(len(row_genes)):
        for j in range(len(genera_info)):
            v = M[i, j]
            is_core = v >= 0.90
            if is_core:
                ax_c.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, edgecolor="#d62728", linewidth=2.2, zorder=5))
            ax_c.text(j, i, "-" if v == 0 else f"{v:.2f}", ha="center", va="center", fontsize=8.0,
                      color="white" if v < 0.55 else "black", fontweight="bold" if is_core else "normal")
    ax_c.set_xticks(range(len(genera_info)))
    ax_c.set_xticklabels([f"{g}\n(n={n})" for g, n in genera_info], fontsize=8.0, fontweight="bold", rotation=40, ha="right", rotation_mode="anchor")
    ax_c.set_yticks(range(len(row_genes)))
    ax_c.set_yticklabels([row_labels[g] for g in row_genes], fontsize=8.6)
    ax_c.tick_params(length=0)
    sep = len(translesion) - 0.5
    ax_c.axhline(sep, color="white", lw=2.5)
    ax_c.axhline(sep, color="#333333", lw=0.9)
    for x in np.arange(-0.5, len(genera_info), 1):
        ax_c.axvline(x, color="white", lw=1.0)
    for y in np.arange(-0.5, len(row_genes), 1):
        ax_c.axhline(y, color="white", lw=0.5)
    ax_c.set_title("Site 59 core vs. accessory traits", fontsize=10.2, fontweight="bold", pad=10)
    cbar = fig.colorbar(im, ax=ax_c, fraction=0.045, pad=0.04, shrink=0.82)
    cbar.set_label("Presence fraction", fontsize=8.5)
    cbar.ax.tick_params(labelsize=7.8)
    ax_c.legend([Rectangle((0, 0), 1, 1, fill=False, edgecolor="#d62728", linewidth=2.2)], [r"Core ($\geq 0.90$)"],
                loc="upper right", bbox_to_anchor=(1.0, -0.20), frameon=False, fontsize=8.0)
    ax_c.text(-0.24, 1.05, "c", transform=ax_c.transAxes, fontsize=13, fontweight="bold", va="top")

    fig.savefig(os.path.join(OUT, "fig6_phylo_pangenome.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(OUT, "fig6_phylo_pangenome.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved fig6_phylo_pangenome.pdf")


REPLICON_LENGTHS = json.load(
    open(os.path.join(ROOT, "reproduction", "B_comparative", "results", "replicon", "replicon_summary.json"))
)["contigs"]


def generate_fig9_plasmid_and_crossfeeding():
    """Regenerate Fig. 9 with verified KOfam/Prokka/geNomad gene names, truncated pgk* flag,
    all three 234-kb plasmid carriers highlighted in Panel d, and explicit MAG/WGS soil labels in Panel e."""
    data_dir = os.path.join(ROOT, "analyses-ibex", "figures", "data")
    tracks = [
        ("MR60-2 (WGS, isolate)", "contig_3", "MR60-2_contig_3.tsv"),
        ("MR60-28 (WGS, isolate)", "contig_1", "MR60-28_contig_1.tsv"),
        ("EQ60_MAG03 (MAG)", "ctg1401", "MAG03_ctg1401.tsv"),
    ]

    def classify(row):
        acc = row.get("annotation_accessions") or ""
        desc = (row.get("annotation_description") or "").lower()
        if "K08965" in acc or "rubisco_large" in desc or ("ribulose" in desc and "large" in desc):
            return "rbcl", "cbbM"
        if "hydrogenase" in desc or "ni,fe-hydrogenase" in desc:
            return "hyd", None
        if acc and acc != "NA":
            return "annot", None
        return "hypoth", None

    def kos(acc):
        if not acc or acc == "NA":
            return set()
        return {x for x in acc.split(";") if x and x[0] == "K"}

    # Exact relative offsets (bp from cbbM start 95351 on MR60-2 contig_3) verified from
    # replicon_genes_MR60-2.tsv, kofam_significant.tsv.gz, and MR60-2_contig_3.tsv
    cbb_full_offsets = {-6300, -5246, -4198, -3314, -1128, 1800}
    pgk_frag_offset = -1304  # contig_3_86: 94047..94220, 174 bp (57 aa coding + stop) truncated fragment
    # 20 hydrogenase/maturation/regulatory ORFs (excluding interspersed 73-aa norV ORF at +11922)
    hyd_offsets = {
        2609, 3553, 5268, 6370, 8176, 8897, 9511, 10164, 10631, 11077,
        12143, 12658, 13763, 14104, 14965, 17212, 17436, 18596, 19664, 21349,
    }
    norv_offset = 11922  # contig_3_100 (73 aa Prokka norV, no KOfam/geNomad hydrogenase hit)

    fig = plt.figure(figsize=(14.0, 10.8))
    gs_top = gridspec.GridSpec(
        2, 2, figure=fig, width_ratios=[4.0, 1.05], height_ratios=[2.4, 1.45],
        wspace=0.20, hspace=0.40, left=0.06, right=0.97, top=0.95, bottom=0.47
    )
    ax_a = fig.add_subplot(gs_top[0, 0])
    ax_c = fig.add_subplot(gs_top[0, 1])
    ax_b = fig.add_subplot(gs_top[1, 0])

    gs_bot = gridspec.GridSpec(
        1, 2, figure=fig, width_ratios=[2.35, 1.15],
        wspace=0.28, left=0.04, right=0.97, top=0.38, bottom=0.05
    )
    ax_d = fig.add_subplot(gs_bot[0, 0])
    ax_e = fig.add_subplot(gs_bot[0, 1])

    # --- Panel a: Megaplasmid synteny ---
    track_data = []
    for label, contig, fname in tracks:
        with open(os.path.join(data_dir, fname)) as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        rbcl_s = next(int(r["start"]) for r in rows if classify(r)[0] == "rbcl")
        track_data.append((label, contig, rows, rbcl_s))

    n = len(track_data)
    track_y = {i: (n - 1 - i) * 1.0 for i in range(n)}
    arrow_h = 0.30
    ko_pos = [defaultdict(list) for _ in range(n)]

    for i, (label, contig, rows, rbcl_s) in enumerate(track_data):
        y = track_y[i]
        L = next(v["length_bp"] for k, v in REPLICON_LENGTHS.items() if label.startswith(k))
        xs, xe = -95.351, (L - 95351) / 1000.0
        ax_a.plot([xs, xe], [y, y], color="#cccccc", lw=1.0, zorder=1)
        for r in rows:
            s, e, strand = int(r["start"]), int(r["end"]), int(r["strand"])
            rel_s = ((s - rbcl_s + 95351) % L) - 95351
            cat, _ = classify(r)
            if rel_s in cbb_full_offsets:
                cat = "cbb"
            elif rel_s == pgk_frag_offset:
                cat = "pgk_frag"
            elif rel_s in hyd_offsets:
                cat = "hyd"
            elif rel_s == norv_offset:
                cat = "annot"
            x0, x1 = rel_s / 1000.0, (rel_s + e - s) / 1000.0
            col = (
                OI["vermillion"] if cat == "rbcl"
                else (OI["orange"] if cat == "cbb"
                      else ("#f6d59e" if cat == "pgk_frag"
                            else (OI["blue"] if cat == "hyd"
                                  else ("#8a8a8a" if cat == "annot" else "#d9d9d9"))))
            )
            z = 6 if cat == "rbcl" else (5.5 if cat in ("cbb", "pgk_frag") else (5 if cat == "hyd" else (3 if cat == "annot" else 2)))
            length = x1 - x0
            xstart, dx = (x0, length) if strand >= 0 else (x1, -length)
            ax_a.add_patch(
                FancyArrow(
                    xstart, y, dx, 0, width=arrow_h * 0.62, head_width=arrow_h,
                    head_length=min(abs(length) * 0.6, 1.6), length_includes_head=True,
                    facecolor=col, lw=0.6 if cat == "rbcl" else 0.25,
                    edgecolor="black" if cat == "rbcl" else col, zorder=z
                )
            )
            for k in kos(r.get("annotation_accessions")):
                ko_pos[i][k].append((x0 + x1) / 2.0)
        ax_a.text(xs - 5, y + 0.33, label, ha="left", va="bottom", fontsize=9.8, fontweight="bold")
        contig_len = next((v["length_bp"] for k, v in REPLICON_LENGTHS.items() if label.replace("\n", " ").strip().startswith(k)), L)
        ax_a.text(xs - 5, y + 0.14, f"{contig} | {contig_len/1000:.1f} kb secondary replicon", ha="left", va="bottom", fontsize=7.8, color="#555555")

    for i in range(n - 1):
        yA, yB = track_y[i] - arrow_h * 0.55, track_y[i + 1] + arrow_h * 0.55
        for k in set(ko_pos[i]) & set(ko_pos[i + 1]):
            pa, pb = ko_pos[i][k], ko_pos[i + 1][k]
            if len(pa) == 1 and len(pb) == 1 and abs(pa[0] - pb[0]) <= 12:
                ax_a.plot([pa[0], pb[0]], [yA, yB], color="#bdbdbd", lw=0.45, alpha=0.55, zorder=1.5)

    ax_a.axvline(0, color=OI["vermillion"], lw=0.7, ls=":", alpha=0.6, zorder=1)
    ax_a.plot([-90, -70], [-0.52, -0.52], color="black", lw=2.2)
    ax_a.text(-80, -0.66, "20 kb", ha="center", va="top", fontsize=8.5)
    ax_a.set_xlim(-100, 140)
    ax_a.set_ylim(-1.26, n - 0.05 + 0.58)
    ax_a.set_yticks([])
    ax_a.set_xlabel("Position relative to cbbM start (kb)", fontsize=9.5)
    ax_a.set_title("Shared ~234 kb cbbM-[NiFe]-hydrogenase secondary replicon across three Site 60 Allorhizobium genomes", fontsize=10.8, fontweight="bold", pad=8)
    for sp in ["top", "right", "left"]:
        ax_a.spines[sp].set_visible(False)
    ax_a.legend(
        handles=[
            Patch(facecolor=OI["vermillion"], edgecolor="black", label="cbbM (Form II RuBisCO)"),
            Patch(facecolor=OI["orange"], label="CBB cluster (cmpR, fbp, prkB, tktB, fbaA, rpe)"),
            Patch(facecolor="#f6d59e", edgecolor="#8a4500", hatch="///", label="pgk* (57-aa fragment; chromosomal pgk supplies PGK)"),
            Patch(facecolor=OI["blue"], label="[NiFe]-hydrogenase & hypABCDEFX/hupR cluster"),
            Patch(facecolor="#8a8a8a", label="Other annotated CDS"),
            Patch(facecolor="#d9d9d9", label="Hypothetical CDS"),
        ],
        loc="lower right", ncol=2, fontsize=7.2, frameon=True, framealpha=0.92, edgecolor="none"
    )
    ax_a.text(-0.06, 1.06, "a", transform=ax_a.transAxes, fontsize=13, fontweight="bold", va="top")

    # --- Panel b: Verified KOfam + Prokka + geNomad gene map (-6.8 to +23.2 kb) ---
    rows0, rbcl_s0 = track_data[0][2], track_data[0][3]
    win_l, win_r = -6800, 23200
    ax_b.plot([win_l / 1000, win_r / 1000], [0, 0], color="#cccccc", lw=1.2, zorder=1)
    # Verified gene symbols from KOfam (kofam_significant.tsv.gz), Prokka (replicon_genes_MR60-2.tsv), and geNomad (MR60-2_contig_3.tsv)
    offset_labels = {
        -6300: ("cmpR", 0.0, 0.34, "top"),
        -5246: ("fbp", 0.0, -0.36, "bot"),
        -4198: ("prkB", 0.0, 0.34, "top"),
        -3314: ("tktB", 0.0, -0.36, "bot"),
        -1304: ("pgk*", -0.15, 0.34, "top"),
        -1128: ("fbaA", 0.12, -0.36, "bot"),
        0: ("cbbM", 0.0, 0.36, "top"),
        1800: ("rpe", 0.0, -0.36, "bot"),
        2609: ("hupU", -0.05, 0.34, "top"),
        3553: ("hupV", 0.0, -0.36, "bot"),
        5268: ("hoxK", 0.0, 0.34, "top"),
        6370: ("hoxL", 0.0, -0.36, "bot"),
        8176: ("hupC", 0.0, 0.34, "top"),
        8897: ("hyaD", 0.0, -0.36, "bot"),
        9511: ("hupE", 0.0, 0.34, "top"),
        10164: ("hypC", 0.0, -0.36, "bot"),
        10631: ("hyaE", 0.0, 0.34, "top"),
        11077: ("hupH", 0.0, -0.36, "bot"),
        11922: ("norV*", -0.25, -0.72, "bot"),
        12143: ("hybE", 0.0, 0.70, "top"),
        12658: ("PF00374", 0.15, -0.72, "bot"),
        13763: ("hypA", -0.10, 0.34, "top"),
        14104: ("hypB", 0.10, -0.36, "bot"),
        14965: ("hypF", 0.0, 0.34, "top"),
        17212: ("hypC", -0.10, -0.36, "bot"),
        17436: ("hypD", 0.15, 0.34, "top"),
        18596: ("hypE", 0.0, -0.36, "bot"),
        19664: ("hypX", 0.0, 0.34, "top"),
        21349: ("hupR", 0.0, -0.36, "bot"),
    }
    for r in rows0:
        s, e, strand = int(r["start"]), int(r["end"]), int(r["strand"])
        rel_s = s - rbcl_s0
        if rel_s < win_l or rel_s > win_r:
            continue
        cat, _ = classify(r)
        if rel_s in cbb_full_offsets:
            cat = "cbb"
        elif rel_s == pgk_frag_offset:
            cat = "pgk_frag"
        elif rel_s in hyd_offsets:
            cat = "hyd"
        elif rel_s == norv_offset:
            cat = "annot"
        x0, x1 = rel_s / 1000.0, (e - rbcl_s0) / 1000.0
        col = (
            OI["vermillion"] if cat == "rbcl"
            else (OI["orange"] if cat == "cbb"
                  else ("#f6d59e" if cat == "pgk_frag"
                        else (OI["blue"] if cat == "hyd"
                              else ("#8a8a8a" if cat == "annot" else "#d9d9d9"))))
        )
        length = x1 - x0
        xstart, dx = (x0, length) if strand >= 0 else (x1, -length)
        ax_b.add_patch(
            FancyArrow(
                xstart, 0, dx, 0, width=0.28, head_width=0.45,
                head_length=min(abs(length) * 0.55, 0.35), length_includes_head=True,
                facecolor=col, edgecolor="#8a4500" if cat == "pgk_frag" else "black",
                linewidth=0.7 if cat == "pgk_frag" else 0.45,
                hatch="///" if cat == "pgk_frag" else None, zorder=5
            )
        )
        if rel_s in offset_labels:
            lbl, xoff, yoff, pos_tag = offset_labels[rel_s]
            va_val = "bottom" if pos_tag == "top" else "top"
            ax_b.text(
                (x0 + x1) / 2 + xoff, yoff, lbl, ha="center", va=va_val,
                fontsize=7.3, fontstyle="italic",
                fontweight="bold" if lbl in {"cbbM", "prkB", "hoxL", "hypF", "hypX"} else "normal",
                color=OI["vermillion"] if cat == "rbcl" else ("#8a4500" if cat in ("cbb", "pgk_frag") else "#10467a")
            )
    ax_b.set_xlim(-7.2, 23.6)
    ax_b.set_ylim(-0.96, 1.05)
    ax_b.set_yticks([])
    ax_b.set_xlabel("Position relative to cbbM start on MR60-2 secondary replicon (kb; 89.1-118.2 kb; *pgk* = 57-aa fragment)", fontsize=9.0)
    ax_b.set_title("CBB locus (6 enzyme genes, divergent cmpR, pgk* fragment) and [NiFe]-hydrogenase/hypABCDEFX supercluster", fontsize=9.5, fontweight="bold", pad=6)
    for sp in ["top", "right", "left"]:
        ax_b.spines[sp].set_visible(False)
    ax_b.axvspan(-6.3, 2.5, color=OI["orange"], alpha=0.09, zorder=0)
    ax_b.axvspan(2.6, 22.8, color=OI["blue"], alpha=0.07, zorder=0)
    ax_b.text(-0.06, 1.08, "b", transform=ax_b.transAxes, fontsize=13, fontweight="bold", va="top")

    # --- Panel c: Chromosome vs plasmid RuBisCO/RLP count ---
    bars = ax_c.bar([0, 1], [14, 4], color=[OI["grey"], OI["vermillion"]], edgecolor="black", linewidth=0.7, width=0.58)
    for b, v in zip(bars, [14, 4]):
        ax_c.text(b.get_x() + b.get_width() / 2, v + 0.3, str(v), ha="center", va="bottom", fontsize=10.5, fontweight="bold")
    ax_c.text(1, 1.8, "All 4 in\nSite 60", ha="center", va="center", fontsize=8.0, color="white", fontweight="bold")
    ax_c.set_xticks([0, 1])
    ax_c.set_xticklabels(["Chromosome", "Plasmid"], fontsize=9.0)
    ax_c.set_ylabel("RuBisCO / RLP copies", fontsize=9.2)
    ax_c.set_ylim(0, 16.5)
    ax_c.set_title("Catalog RuBisCO/RLP\n(18 copies, 16 genomes)", fontsize=9.5, fontweight="bold")
    for sp in ["top", "right"]:
        ax_c.spines[sp].set_visible(False)
    ax_c.text(-0.24, 1.06, "c", transform=ax_c.transAxes, fontsize=13, fontweight="bold", va="top")

    # --- Panel d: SMETANA cross-feeding network (all 3 SC_134 234-kb plasmid carriers highlighted) ---
    cw_path = os.path.join(ROOT, "provenance", "evidence", "crosswalk.tsv")
    cw = {}
    with open(cw_path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            cw[r["catalog_key"]] = r

    dol = os.path.join(ROOT, "analyses-ibex", "09_metabolic_complementarity", "results", "focal_s60_DoL_genera_detailed.tsv")
    compound_map = {
        "M_cpd00129_e0": ("L-proline", "osmolyte"),
        "M_cpd10515_e0": ("Fe2+", "metal"),
        "M_cpd00028_e0": ("heme", "cofactor"),
        "M_cpd00025_e0": ("H2O2", "redox"),
        "M_cpd00084_e0": ("L-cysteine", "amino acid / S"),
    }
    class_color = {
        "osmolyte": OI["purple"], "metal": OI["vermillion"], "cofactor": OI["green"],
        "redox": OI["blue"], "amino acid / S": OI["orange"], "other": "#bdbdbd",
    }
    hab_color = {"surfacewater": OI["skyblue"], "sediment": OI["orange"], "biofilm": OI["green"]}
    # All three SC_134 carriers of the collinear ~234-kb CBB-hydrogenase plasmid
    highlight = {"41_MR60-2-filled", "14_MR60-28-filled", "METAMDBG-CONCOCT-60-WR1_4-filled"}

    edge_w = defaultdict(float)
    edge_cls = defaultdict(lambda: defaultdict(float))
    node_set = set()
    with open(dol) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            try:
                s = float(r["smetana"])
            except ValueError:
                continue
            if s < 0.1:
                continue
            d, rc, cpd = r["donor"], r["receiver"], r["compound"]
            node_set.update([d, rc])
            edge_w[(d, rc)] += s
            cls = compound_map.get(cpd, (None, "other"))[1]
            edge_cls[(d, rc)][cls] += s

    G = nx.DiGraph()
    for n_id in node_set:
        key = n_id.replace("-filled", "")
        row = cw.get(key, {})
        gen = (row.get("gtdb_taxon") or "?").split(" ")[0]
        paper_id = row.get("genome") or key
        G.add_node(n_id, genus=gen, paper_id=paper_id, hab=row.get("microhabitat", "?"))
    for (d, rc), w in edge_w.items():
        dom = max(edge_cls[(d, rc)].items(), key=lambda kv: kv[1])[0]
        G.add_edge(d, rc, weight=w, cls=dom)

    pos = nx.spring_layout(G, k=2.8, seed=3, weight="weight", iterations=500)
    xs = np.array([p[0] for p in pos.values()])
    ys = np.array([p[1] for p in pos.values()])
    cx, cy = xs.mean(), ys.mean()
    for n_id in pos:
        pos[n_id] = (1.22 * (pos[n_id][0] - cx), 1.08 * (pos[n_id][1] - cy))
    keys = list(pos.keys())
    for _ in range(80):
        for i in range(len(keys)):
            for j in range(i + 1, len(keys)):
                a, b = keys[i], keys[j]
                dx, dy = pos[a][0] - pos[b][0], pos[a][1] - pos[b][1]
                dist = (dx * dx + dy * dy) ** 0.5
                if 1e-6 < dist < 0.46:
                    push = (0.46 - dist) / 2
                    pos[a] = (pos[a][0] + dx / dist * push, pos[a][1] + dy / dist * push)
                    pos[b] = (pos[b][0] - dx / dist * push, pos[b][1] - dy / dist * push)

    node_colors = [hab_color.get(G.nodes[n_id]["hab"], OI["grey"]) for n_id in G.nodes]
    in_deg = dict(G.in_degree(weight="weight"))
    out_deg = dict(G.out_degree(weight="weight"))
    sizes = [420 + 130 * (in_deg[n_id] + out_deg[n_id]) for n_id in G.nodes]
    edgecols = ["black" if n_id in highlight else "white" for n_id in G.nodes]
    lws = [3.0 if n_id in highlight else 1.0 for n_id in G.nodes]

    for cls in class_color:
        es = [(u, v) for u, v, dd in G.edges(data=True) if dd["cls"] == cls]
        if not es:
            continue
        ws = [G[u][v]["weight"] for u, v in es]
        nx.draw_networkx_edges(
            G, pos, edgelist=es, ax=ax_d, edge_color=class_color[cls],
            width=[0.6 + 2.4 * (w / max(ws)) for w in ws], alpha=0.62,
            arrows=True, arrowsize=11, connectionstyle="arc3,rad=0.08", node_size=sizes
        )
    nx.draw_networkx_nodes(G, pos, ax=ax_d, node_color=node_colors, node_size=sizes, edgecolors=edgecols, linewidths=lws)
    labels = {n_id: f"{G.nodes[n_id]['genus']}\n({G.nodes[n_id]['paper_id']})" for n_id in G.nodes}
    nx.draw_networkx_labels(
        G, pos, labels=labels, ax=ax_d, font_size=7.5, font_weight="bold",
        bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="none", alpha=0.72)
    )
    ax_d.set_title("Site 60 metabolic cross-feeding network (SMETANA >= 0.1)", fontsize=10.8, fontweight="bold", pad=8)
    ax_d.axis("off")
    ax_d.margins(0.18)

    hab_leg = [
        Patch(facecolor=hab_color["surfacewater"], edgecolor="k", label="Surface water"),
        Patch(facecolor=hab_color["sediment"], edgecolor="k", label="Sediment"),
        Patch(facecolor=hab_color["biofilm"], edgecolor="k", label="Biofilm"),
        Patch(facecolor="white", edgecolor="black", linewidth=2.6, label=r"234-kb CBB-H$_2$ase plasmid carrier"),
    ]
    cls_leg = [
        Line2D([0], [0], color=class_color[c], lw=2.8, label=lbl)
        for c, lbl in [
            ("osmolyte", "Osmolyte (L-proline)"),
            ("metal", r"Metal (Fe$^{2+}$)"),
            ("cofactor", "Cofactor (heme)"),
            ("redox", r"Redox (H$_2$O$_2$)"),
            ("amino acid / S", "Amino acid / S (L-Cys)"),
            ("other", "Other metabolites"),
        ]
    ]
    leg1 = ax_d.legend(handles=hab_leg, loc="upper left", bbox_to_anchor=(-0.14, 1.02), fontsize=7.3, frameon=True, framealpha=0.92, edgecolor="#cccccc", title="Microhabitat & replicon", title_fontsize=7.7)
    ax_d.add_artist(leg1)
    ax_d.legend(handles=cls_leg, loc="lower left", bbox_to_anchor=(-0.14, -0.04), fontsize=7.3, frameon=True, framealpha=0.92, edgecolor="#cccccc", title="Exchanged metabolite class", title_fontsize=7.7)
    ax_d.set_xlim(-2.22, 1.52)
    ax_d.text(-0.06, 1.05, "d", transform=ax_d.transAxes, fontsize=13, fontweight="bold", va="top")

    # --- Panel e: Community MRO (explicitly documenting 59-MR-SR1 MAG vs WGS split) ---
    mro = [
        ("Site 59", "Soil (MAGs)", 0.786),
        ("Site 59", "Sediment", 0.752),
        ("Site 59", "Soil (WGS)", 0.861),
        ("Site 59", "Surface water", 0.764),
        ("Site 60", "Biofilm", 0.773),
        ("Site 60", "Sediment", 0.763),
        ("Site 60", "Surface water", 0.777),
    ]
    site_col = {"Site 59": OI["blue"], "Site 60": OI["vermillion"]}
    ypos = np.arange(len(mro))[::-1]
    vals = [v for _, _, v in mro]
    ax_e.barh(ypos, vals, color=[site_col[s] for s, _, _ in mro], edgecolor="black", linewidth=0.6, height=0.64)
    for y, v in zip(ypos, vals):
        ax_e.text(v + 0.005, y, f"{v:.3f}", va="center", ha="left", fontsize=8.4)
    ax_e.set_yticks(ypos)
    ax_e.set_yticklabels([f"{s} {h}" for s, h, _ in mro], fontsize=8.4)
    ax_e.set_xlim(0.68, 0.92)
    ax_e.set_ylim(-0.6, len(mro) - 0.1)
    ax_e.set_xlabel("Metabolic resource overlap (MRO)", fontsize=9.5)
    ax_e.set_title("Uniformly high niche overlap across sites", fontsize=10.5, fontweight="bold", pad=12)
    ax_e.axvline(np.mean(vals), color="#444444", ls="--", lw=1.0)
    ax_e.text(np.mean(vals), len(mro) - 0.35, f"Mean = {np.mean(vals):.3f}", fontsize=8.0, ha="center", va="bottom", color="#444444")
    for sp in ["top", "right"]:
        ax_e.spines[sp].set_visible(False)
    ax_e.legend(
        handles=[
            Patch(facecolor=site_col["Site 59"], edgecolor="k", label="Site 59 (hypersaline)"),
            Patch(facecolor=site_col["Site 60"], edgecolor="k", label="Site 60 (oasis)"),
        ],
        loc="lower right", fontsize=8.0, frameon=False
    )
    ax_e.text(-0.28, 1.05, "e", transform=ax_e.transAxes, fontsize=13, fontweight="bold", va="top")

    fig.savefig(os.path.join(OUT, "fig9_plasmid_crossfeeding.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(OUT, "fig9_plasmid_crossfeeding.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved fig9_plasmid_crossfeeding.pdf")


def generate_figS6_genus_bgc():
    """Regenerate Fig. S6 with clean GenomeID join (Vreelandella n=8, Unclassified n=5) verified against
    reproduction/E_bgc and with the captioned right-hand site-provenance bar chart."""
    s9 = pd.read_excel(XLSX, sheet_name="Table S9", header=2)
    s10 = pd.read_excel(XLSX, sheet_name="Table S10", header=2)
    s9 = s9[s9["GenomeID"].notna() & s9["sequencing ID"].notna() & ~s9["GenomeID"].astype(str).str.startswith("Total")].copy()
    assert len(s9) == 211

    # Verify total regions per genome against reproduction/E_bgc/results/regions_per_genome.tsv
    key_map = {r["genome_id"]: r["catalog_key"] for r in csv.DictReader(open(os.path.join(ROOT, "data", "genome_files.tsv")), delimiter="\t")}
    ebgc = {r["catalog_key"]: int(r["regions"]) for r in csv.DictReader(open(os.path.join(ROOT, "reproduction", "E_bgc", "results", "regions_per_genome.tsv")), delimiter="\t")}
    for _, row in s9.iterrows():
        gid = str(row["GenomeID"]).strip()
        assert int(row["Biosynthetic Regions"]) == ebgc[key_map[gid]], f"E_bgc mismatch on {gid}"

    # Clean exact join on GenomeID -> zero broken joins
    s9["gid"] = s9["GenomeID"].astype(str).str.strip()
    s10["gid"] = s10["genome ID"].astype(str).str.strip()
    m9 = s9.merge(s10[["gid", "site_norm", "class", "genus"]], on="gid", how="left")
    assert m9["site_norm"].isna().sum() == 0
    m9["genus_clean"] = m9["genus"].fillna("Unclassified").astype(str).str.strip().replace("", "Unclassified")
    assert (m9["genus_clean"] == "Vreelandella").sum() == 8
    assert (m9["genus_clean"] == "Unclassified").sum() == 5

    meta_cols = {
        "GenomeID", "genome type", "sequencing ID", "Taxon (GTDB-tk)", "Gram type",
        "Calculation", "Biosynthetic Regions", "Estimated Biosynthetic  product",
        "gid", "site_norm", "class", "genus", "genus_clean",
    }
    bgc_cols = [c for c in s9.columns if c not in meta_cols]
    for c in bgc_cols + ["Biosynthetic Regions"]:
        m9[c] = pd.to_numeric(m9[c], errors="coerce").fillna(0)

    top_genera = m9.groupby("genus_clean")["Biosynthetic Regions"].sum().sort_values(ascending=False).head(25).index.tolist()
    order = top_genera[::-1]
    sub_g = m9[m9["genus_clean"].isin(top_genera)].groupby("genus_clean")[bgc_cols].mean().loc[order]
    g_counts = m9.groupby("genus_clean").size().loc[order]
    g_mean_tot = m9.groupby("genus_clean")["Biosynthetic Regions"].mean().loc[order]

    # Site provenance per genus
    prov_col = {"Site 59 only": OI["blue"], "Site 60 only": OI["vermillion"], "Shared": OI["green"]}
    g_prov = {}
    for g in order:
        sites = set(m9[m9["genus_clean"] == g]["site_norm"].unique())
        if sites == {"Site59"}:
            g_prov[g] = "Site 59 only"
        elif sites == {"Site60"}:
            g_prov[g] = "Site 60 only"
        else:
            g_prov[g] = "Shared"

    clean_col_names = [c.replace("\n", " ").replace("Metallophoe", "Metallophore") for c in bgc_cols]

    fig = plt.figure(figsize=(15.4, 8.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[4.8, 1.05], wspace=0.06, left=0.14, right=0.96, top=0.91, bottom=0.22)
    ax = fig.add_subplot(gs[0, 0])
    ax_bar = fig.add_subplot(gs[0, 1], sharey=ax)

    im = ax.imshow(sub_g.values, aspect="auto", cmap="Purples")
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([f"{g} (n={g_counts[g]})" for g in order], fontsize=8.5, fontstyle="italic")
    ax.set_xticks(range(len(bgc_cols)))
    ax.set_xticklabels(clean_col_names, fontsize=8.0, rotation=45, ha="right")
    for i in range(sub_g.shape[0]):
        for j in range(sub_g.shape[1]):
            val = sub_g.values[i, j]
            if val >= 0.1:
                ax.text(j, i, f"{val:.1f}", ha="center", va="center", fontsize=6.4, color="white" if val > 2.2 else "black")
    ax.set_title("Mean antiSMASH BGC regions per genome across top 25 genera (by total BGC count)", fontsize=10.2, fontweight="bold", pad=10)

    # Colorbar horizontally below heatmap
    cax = fig.add_axes([0.22, 0.04, 0.38, 0.018])
    cbar = fig.colorbar(im, cax=cax, orientation="horizontal")
    cbar.set_label("Mean BGC regions per genome (per category)", fontsize=8.5)
    cbar.ax.tick_params(labelsize=7.8)

    # Right-hand site-provenance bar chart
    y_idx = np.arange(len(order))
    bar_vals = [g_mean_tot[g] for g in order]
    bar_cols = [prov_col[g_prov[g]] for g in order]
    ax_bar.barh(y_idx, bar_vals, color=bar_cols, edgecolor="#333333", linewidth=0.5, height=0.72)
    for yi, bv in zip(y_idx, bar_vals):
        ax_bar.text(bv + 0.35, yi, f"{bv:.1f}", va="center", ha="left", fontsize=7.6, color="#222222")
    ax_bar.set_xlim(0, max(bar_vals) * 1.24)
    ax_bar.set_xlabel("Mean total BGCs\nper genome", fontsize=8.8)
    ax_bar.set_title("Total BGCs & site", fontsize=9.8, fontweight="bold", pad=10)
    plt.setp(ax_bar.get_yticklabels(), visible=False)
    ax_bar.tick_params(axis="y", length=0)
    for sp in ["top", "right"]:
        ax_bar.spines[sp].set_visible(False)
    ax_bar.grid(axis="x", color="#eeeeee", lw=0.6)
    ax_bar.set_axisbelow(True)
    ax_bar.legend(
        handles=[Patch(facecolor=prov_col[k], edgecolor="#333333", lw=0.5, label=k) for k in ("Site 59 only", "Site 60 only", "Shared")],
        loc="lower right", bbox_to_anchor=(1.0, -0.22), frameon=True, edgecolor="#cccccc", fontsize=7.6, title="Site provenance", title_fontsize=7.8
    )

    fig.savefig(os.path.join(OUT, "figS6_genus_bgc.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(OUT, "figS6_genus_bgc.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved figS6_genus_bgc.pdf")


def generate_figS5_endemicity():
    """Regenerate Fig. S5 (GTDB R226 fastANI distribution & match category breakdown)."""
    end_tsv = os.path.join(ROOT, "analyses-ibex", "07_endemicity", "results", "endemicity_per_genome_fastani.tsv")
    edf = pd.read_csv(end_tsv, sep="\t")
    edf["best_ani_num"] = pd.to_numeric(edf["best_ani"], errors="coerce")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.4), gridspec_kw={"width_ratios": [1.15, 1.0], "wspace": 0.25})
    s59_ani = edf[(edf["site"] == "S59") & (edf["best_ani_num"] > 0)]["best_ani_num"]
    s60_ani = edf[(edf["site"] == "S60") & (edf["best_ani_num"] > 0)]["best_ani_num"]
    bins = np.linspace(80, 100, 21)
    ax1.hist(s59_ani, bins=bins, alpha=0.65, color=OI["blue"], label=f"Site 59 hypersaline (n={len(edf[edf['site']=='S59'])})")
    ax1.hist(s60_ani, bins=bins, alpha=0.65, color=OI["vermillion"], label=f"Site 60 oasis (n={len(edf[edf['site']=='S60'])})")
    ax1.axvline(95.0, color="black", ls="--", lw=1.2)
    ax1.text(94.8, ax1.get_ylim()[1] * 0.97, "95% ANI\n(species boundary)", fontsize=8.0, va="top", ha="right")
    ax1.set_xlabel("Best-hit ANI to nearest GTDB R226 representative (%)", fontsize=9.2)
    ax1.set_ylabel("Genome count", fontsize=9.2)
    ax1.set_title("Best-hit ANI distribution against GTDB R226", fontsize=10.2, fontweight="bold")
    ax1.legend(loc="center left", fontsize=8.2, frameon=True)
    for sp in ["top", "right"]:
        ax1.spines[sp].set_visible(False)
    ax1.text(-0.14, 1.06, "a", transform=ax1.transAxes, fontsize=13, fontweight="bold", va="top")

    groups = [
        (f"All\n(n={len(edf)})", edf),
        (f"Site 59\n(n={len(edf[edf['site']=='S59'])})", edf[edf["site"] == "S59"]),
        (f"Site 60\n(n={len(edf[edf['site']=='S60'])})", edf[edf["site"] == "S60"]),
        (f"Isolate WGS\n(n={len(edf[edf['source']=='WGS'])})", edf[edf["source"] == "WGS"]),
        (f"MAGs\n(n={len(edf[edf['source']=='MAG'])})", edf[edf["source"] == "MAG"]),
    ]
    x2 = np.arange(len(groups))
    c_cos, c_reg, c_end = "#4182a4", "#eb93a2", "#c84646"
    p_cos = [((g["endemicity"] == "cosmopolitan").sum() / len(g) * 100) for _, g in groups]
    p_reg = [((g["endemicity"] == "regional").sum() / len(g) * 100) for _, g in groups]
    p_end = [((g["endemicity"] == "unmatched").sum() / len(g) * 100) for _, g in groups]
    ax2.bar(x2, p_cos, width=0.62, color=c_cos, label=r"Cosmopolitan ($\geq 95\%$ ANI)")
    ax2.bar(x2, p_reg, bottom=p_cos, width=0.62, color=c_reg, label="Regional (80-95% ANI)")
    ax2.bar(x2, p_end, bottom=np.array(p_cos) + np.array(p_reg), width=0.62, color=c_end, label=r"Unmatched (no hit $\geq$80% ANI)")
    for xi, c_v, r_v in zip(x2, p_cos, p_reg):
        ax2.text(xi, c_v / 2, f"{c_v:.1f}%", ha="center", va="center", color="white", fontsize=8.0, fontweight="bold")
        ax2.text(xi, c_v + r_v / 2, f"{r_v:.1f}%", ha="center", va="center", color="#222222", fontsize=8.0, fontweight="bold")
        ax2.text(xi, c_v + r_v + (100 - c_v - r_v) / 2, f"{100 - c_v - r_v:.1f}%", ha="center", va="center", color="white", fontsize=8.0, fontweight="bold")
    ax2.set_xticks(x2)
    ax2.set_xticklabels([lbl for lbl, _ in groups], fontsize=8.5)
    ax2.set_ylim(0, 100)
    ax2.set_ylabel("Genomes (%)", fontsize=9.2)
    ax2.set_title("GTDB R226 reference match categories", fontsize=10.2, fontweight="bold")
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3, fontsize=7.6, frameon=False)
    for sp in ["top", "right"]:
        ax2.spines[sp].set_visible(False)
    ax2.text(-0.14, 1.06, "b", transform=ax2.transAxes, fontsize=13, fontweight="bold", va="top")

    fig.savefig(os.path.join(OUT, "figS5_endemicity.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(OUT, "figS5_endemicity.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved figS5_endemicity.pdf")


def generate_figS8b_mobilome():
    """Regenerate Fig. S8b (analyses-ibex/figures/FigB_mobilome_contrast.pdf/.png) to match its caption exactly:
    defense system density (systems/Mb), CRISPR-Cas prevalence across all/isolate/class subsets, and top-14 defense families,
    with NO nested 'a'/'b' labels conflicting with outer Fig. S8b."""
    mob_dir = os.path.join(ROOT, "analyses-ibex", "13_mobilome_contrast")
    df = pd.read_csv(os.path.join(mob_dir, "per_genome_metrics.tsv"), sep="\t")
    st = pd.read_csv(os.path.join(mob_dir, "stats_results.tsv"), sep="\t")
    tc = pd.read_csv(os.path.join(mob_dir, "type_composition.tsv"), sep="\t")

    df["def_per_mbp"] = df["n_defense_systems"] / df["genome_size_mbp"]
    p_map = {(r["subset"], r["metric"]): float(r["p_value"]) for _, r in st.iterrows()}

    subsets = [
        ("All\n(131 vs 80)", "all", df),
        ("Isolates\n(91 vs 33)", "isolates", df[df["source"] == "WGS"]),
        ("Gamma iso.\n(43 vs 9)", "iso_Gammaproteobacteria", df[(df["source"] == "WGS") & (df["cls"] == "Gammaproteobacteria")]),
        ("Bacilli iso.\n(46 vs 17)", "iso_Bacilli", df[(df["source"] == "WGS") & (df["cls"] == "Bacilli")]),
    ]

    fig = plt.figure(figsize=(14.6, 4.9))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.0, 1.40], wspace=0.36, left=0.05, right=0.98, top=0.86, bottom=0.16)
    ax1, ax2, ax3 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 2])

    c59, c60 = OI["blue"], OI["vermillion"]
    x = np.arange(len(subsets))
    w = 0.36

    # Left: Defense system density (systems per Mb, mean +/- SE + median dots)
    m59, m60, se59, se60 = [], [], [], []
    for _, key, sub in subsets:
        v59 = sub[sub["site"] == "S59"]["def_per_mbp"].dropna()
        v60 = sub[sub["site"] == "S60"]["def_per_mbp"].dropna()
        m59.append(v59.mean()); m60.append(v60.mean())
        se59.append(v59.sem()); se60.append(v60.sem())
    ax1.bar(x - w / 2, m59, width=w, yerr=se59, capsize=2.5, color=c59, edgecolor="#222222", lw=0.6, label="Site 59 pond")
    ax1.bar(x + w / 2, m60, width=w, yerr=se60, capsize=2.5, color=c60, edgecolor="#222222", lw=0.6, label="Site 60 oasis")
    for xi, (_, key, _) in enumerate(subsets):
        pv = p_map[(key, "def_per_mbp")]
        y_top = max(m59[xi] + se59[xi], m60[xi] + se60[xi]) + 0.14
        p_txt = f"P={pv:.4f}" if pv < 0.01 else f"P={pv:.2f}"
        ax1.text(xi, y_top, p_txt, ha="center", va="bottom", fontsize=7.6, color="#222222",
                 fontweight="bold" if pv < 0.05 else "normal")
    ax1.set_xticks(x)
    ax1.set_xticklabels([s[0] for s in subsets], fontsize=8.0)
    ax1.set_ylabel("Defense systems per Mb (mean ± SE)", fontsize=8.8)
    ax1.set_ylim(0, 3.6)
    ax1.set_title("Anti-phage defense density", fontsize=10.0, fontweight="bold", pad=8)
    ax1.legend(loc="upper right", fontsize=7.8, frameon=True, framealpha=0.92, edgecolor="#cccccc")
    for sp in ["top", "right"]:
        ax1.spines[sp].set_visible(False)

    # Middle: Typed CRISPR-Cas prevalence (%)
    cr59, cr60 = [], []
    for _, key, sub in subsets:
        cr59.append((sub[sub["site"] == "S59"]["crispr_cas"] > 0).mean() * 100.0)
        cr60.append((sub[sub["site"] == "S60"]["crispr_cas"] > 0).mean() * 100.0)
    ax2.bar(x - w / 2, cr59, width=w, color=c59, edgecolor="#222222", lw=0.6)
    ax2.bar(x + w / 2, cr60, width=w, color=c60, edgecolor="#222222", lw=0.6)
    for xi, (_, key, _) in enumerate(subsets):
        pv = p_map[(key, "n_crispr_arrays")]
        y_top = max(cr59[xi], cr60[xi]) + 2.5
        p_txt = f"P={pv:.4f}" if pv < 0.01 else f"P={pv:.2f}"
        ax2.text(xi, y_top, p_txt, ha="center", va="bottom", fontsize=7.6, color="#222222",
                 fontweight="bold" if pv < 0.05 else "normal")
    ax2.set_xticks(x)
    ax2.set_xticklabels([s[0] for s in subsets], fontsize=8.0)
    ax2.set_ylabel("Genomes with typed CRISPR-Cas (%)", fontsize=8.8)
    ax2.set_ylim(0, 84)
    ax2.set_title("CRISPR-Cas prevalence (array-count P)", fontsize=10.0, fontweight="bold", pad=8)
    for sp in ["top", "right"]:
        ax2.spines[sp].set_visible(False)

    # Right: Top 14 defense system families by share of site total
    tc_all = tc[tc["subset"] == "all"].copy()
    tc_all["tot"] = tc_all["S59"] + tc_all["S60"]
    top14 = tc_all.sort_values("tot", ascending=False).head(14).iloc[::-1]
    y3 = np.arange(len(top14))
    h3 = 0.38
    ax3.barh(y3 + h3 / 2, top14["pct59"].values, height=h3, color=c59, edgecolor="#222222", lw=0.4, label="Site 59")
    ax3.barh(y3 - h3 / 2, top14["pct60"].values, height=h3, color=c60, edgecolor="#222222", lw=0.4, label="Site 60")
    ax3.set_yticks(y3)
    ax3.set_yticklabels(top14["type"].tolist(), fontsize=7.8)
    ax3.set_xlabel("Share of site defense systems (%)", fontsize=8.8)
    ax3.set_title("Top 14 defense system families", fontsize=10.0, fontweight="bold", pad=8)
    ax3.grid(axis="x", color="#eeeeee", lw=0.6)
    ax3.set_axisbelow(True)
    for sp in ["top", "right"]:
        ax3.spines[sp].set_visible(False)

    fig_dir = os.path.join(ROOT, "analyses-ibex", "figures")
    os.makedirs(fig_dir, exist_ok=True)
    fig.savefig(os.path.join(fig_dir, "FigB_mobilome_contrast.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(fig_dir, "FigB_mobilome_contrast.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved FigB_mobilome_contrast.pdf")


def generate_figS9_genus_sulfur():
    """Regenerate Fig. S9 directly from Table S10 as a dot plot (dot size = genome count, color = within-genus prevalence),
    with accurate genus counts (Idiomarina n=10) and including Pannonibacter and all key Site 60 Sox-bearing genera."""
    s10 = pd.read_excel(XLSX, sheet_name="Table S10", header=2)
    s59 = s10[s10["site_norm"] == "Site59"].copy()
    s60 = s10[s10["site_norm"] == "Site60"].copy()

    subsystems = [
        ("Cysteine synthesis", "Cysteine synthesis"),
        ("Bacterial pathways for dimethylsulfoniopropionate and acrylate catabolism", "DMSP / acrylate catabolism"),
        ("Sulfur transport related cluster", "Sulfur transport"),
        ("Taurine and alkanesulfonate utilization as sulfur sources", "Taurine / alkanesulfonate utilization"),
        ("Sox thiosulfate oxidation system", "Sox thiosulfate oxidation"),
        ("Tetrathionate respiration", "Tetrathionate respiration"),
        ("Sulfate reduction-associated complexes", "Sulfate reduction complexes"),
        ("Adenylylsulfate reductase", "Adenylylsulfate reductase"),
        ("Sulfate assimilation related cluster", "Sulfate assimilation"),
        ("Anaerobic dimethyl sulfoxide reductase (EC 1.8.5.3)", "Anaerobic DMSO reductase"),
        ("Sulfhydrogenase", "Sulfhydrogenase"),
        ("Cysteine dioxygenase containing cluster 1", "Cysteine dioxygenase"),
        ("Adaptation to d-cysteine", "D-cysteine adaptation"),
        ("S-methylmethionine", "S-methylmethionine"),
        ("Sulfur transfer pathway CsdAEL", "Sulfur transfer CsdAEL"),
    ]

    # Top Site 59 named genera (accurate GTDB R226 counts from Table S10)
    g59 = [
        "Bacillus", "Salinivibrio", "Idiomarina", "Halomonas", "Vreelandella",
        "Metabacillus", "Marinobacter", "Modicisalibacter", "Rossellomorea", "Enterobacter",
    ]
    # Top Site 60 named genera + key Sox-bearing genera cited in Results (Pannonibacter, Hydrogenophaga, Roseovarius, Salipiger, Allorhizobium, Rubrivivax, Rhodobacter, SZUA-611)
    g60 = [
        "Bacillus", "Allorhizobium", "Pararheinheimera", "Rheinheimera", "Pseudomonas_E",
        "Pannonibacter", "Hydrogenophaga", "Roseovarius", "Salipiger", "Devosia",
        "Rubrivivax", "Rhodobacter", "SZUA-611",
    ]
    assert (s59["genus"] == "Idiomarina").sum() == 10
    assert (s60["genus"] == "Pannonibacter").sum() == 3

    fig = plt.figure(figsize=(15.4, 7.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[len(g59), len(g60)], wspace=0.08, left=0.22, right=0.87, top=0.90, bottom=0.22)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1], sharey=ax1)

    cmap = plt.get_cmap("YlGnBu")
    norm = Normalize(vmin=0.0, vmax=1.0)
    sc_ref = None

    def draw_dot_panel(ax, df_site, genera, title, show_y=True):
        nonlocal sc_ref
        n_rows = len(subsystems)
        y_coords = np.arange(n_rows)[::-1]
        x_labels = []
        for xi, g in enumerate(genera):
            sub = df_site[df_site["genus"] == g]
            ng = len(sub)
            x_labels.append(f"{g} (n={ng})")
            for yi, (col, _) in zip(y_coords, subsystems):
                cnt = int((pd.to_numeric(sub[col], errors="coerce").fillna(0) > 0).sum())
                if cnt > 0:
                    prev = cnt / ng
                    sz = 38 + 26 * cnt
                    sc_ref = ax.scatter([xi], [yi], s=sz, c=[prev], cmap=cmap, norm=norm,
                                        edgecolor="#222222", linewidth=0.6, zorder=4)
        ax.set_xticks(range(len(genera)))
        ax.set_xticklabels(x_labels, fontsize=8.4, rotation=42, ha="right", fontstyle="italic")
        ax.set_xlim(-0.6, len(genera) - 0.4)
        ax.set_ylim(-0.6, n_rows - 0.4)
        ax.grid(True, color="#efefef", lw=0.6, zorder=0)
        ax.set_axisbelow(True)
        ax.set_title(title, fontsize=11.0, fontweight="bold", pad=10)
        if show_y:
            ax.set_yticks(y_coords)
            ax.set_yticklabels([lbl for _, lbl in subsystems], fontsize=9.0)
        else:
            plt.setp(ax.get_yticklabels(), visible=False)
            ax.tick_params(axis="y", length=0)

    draw_dot_panel(ax1, s59, g59, "Site 59 (hypersaline ponds)", show_y=True)
    draw_dot_panel(ax2, s60, g60, "Site 60 (sulfidic oasis)", show_y=False)

    # Colorbar + dot size legend on right
    cax = fig.add_axes([0.89, 0.50, 0.018, 0.36])
    cbar = fig.colorbar(sc_ref, cax=cax)
    cbar.set_label("Within-genus prevalence", fontsize=8.8)
    cbar.set_ticks([0.0, 0.25, 0.5, 0.75, 1.0])
    cbar.set_ticklabels(["0%", "25%", "50%", "75%", "100%"])

    size_handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#2c7fb8", markeredgecolor="#222222",
               markersize=np.sqrt(38 + 26 * k), label=f"{k}")
        for k in (1, 3, 6, 12)
    ]
    ax2.legend(handles=size_handles, title="Genomes (n)", title_fontsize=8.5, fontsize=8.0,
               loc="lower left", bbox_to_anchor=(1.04, 0.02), frameon=True, edgecolor="#cccccc",
               labelspacing=0.95, handletextpad=0.8)

    fig.savefig(os.path.join(OUT, "figS9_genus_sulfur.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(OUT, "figS9_genus_sulfur.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved figS9_genus_sulfur.png")


def process_pptx_workflow_and_fig3(pptx_path: str) -> None:
    """Clean Slide 1 (Fig. S3 workflow) and Slide 7 (Fig. 3 phylogenomics with programmatic Fig. 3c)
    via python-pptx + soffice + pdftoppm."""
    from pptx import Presentation
    from pptx.util import Inches, Pt

    prs = Presentation(pptx_path)

    # --- Slide 1 (Fig. S3 workflow): fix typos, clipping, and drop removed dark-matter bullet ---
    def fix_slide1(shape):
        if shape.shape_type == 6:
            for s in shape.shapes:
                fix_slide1(s)
        elif shape.has_text_frame:
            full = shape.text
            if "GC con" in full or "Unclassified protein family" in full:
                # Rebuild bullet list cleanly with slightly tighter font so nothing clips at right border
                new_lines = [
                    "• Basic statistics (size, GC content, contigs, plasmids)",
                    "• Taxonomic classification (GTDB-Tk R226)",
                    "• Functional annotation and phylogenetic trait tests",
                    "• Biosynthetic gene clusters (antiSMASH / BiG-SCAPE)",
                    "• Metabolic pathway and cross-feeding analysis",
                ]
                shape.width = Inches(3.45)
                shape.left = Inches(8.72)
                tf = shape.text_frame
                tf.word_wrap = True
                p0 = tf.paragraphs[0]
                fname = p0.runs[0].font.name if p0.runs and p0.runs[0].font.name else "Arial"
                while len(tf.paragraphs) > 1:
                    el = tf.paragraphs[-1]._p
                    el.getparent().remove(el)
                for idx, line in enumerate(new_lines):
                    p = tf.paragraphs[0] if idx == 0 else tf.add_paragraph()
                    p.text = line
                    for r in p.runs:
                        r.font.name = fname
                        r.font.size = Pt(10.5)
                return
            for para in shape.text_frame.paragraphs:
                txt = para.text
                rep = (
                    txt.replace("16s", "16S")
                    .replace("Organic(C/N)", "Organic (C/N)")
                    .replace("Simulated medium+", "Simulated site water +")
                    .replace("low growth carbon source", "low organic carbon")
                    .replace("ONT long reads sequencing", "ONT PromethION long-read sequencing")
                    .replace("Assemble and Binning", "Assembly and binning")
                    .replace("Culture-enabled Genome  catalog", "Culture-enabled genome catalog")
                )
                if rep != txt:
                    fsize = para.runs[0].font.size if para.runs and para.runs[0].font.size else None
                    fname = para.runs[0].font.name if para.runs and para.runs[0].font.name else None
                    fbold = para.runs[0].font.bold if para.runs else None
                    fcol = para.runs[0].font.color.rgb if (para.runs and para.runs[0].font.color and para.runs[0].font.color.type == 1) else None
                    para.text = rep
                    for r in para.runs:
                        if fsize: r.font.size = fsize
                        if fname: r.font.name = fname
                        if fbold is not None: r.font.bold = fbold
                        if fcol: r.font.color.rgb = fcol

    for s in prs.slides[0].shapes:
        fix_slide1(s)

    # --- Slide 7 (Fig. 3 phylogenomics): fix N=131 / N=80 width and embed fixed programmatic Fig. 3c ---
    slide7 = prs.slides[6]
    for s in slide7.shapes:
        if s.has_text_frame and s.text.strip() in ("N=131", "N=80"):
            s.width = Inches(1.15)
            s.left = s.left - Inches(0.15)
    fig3c_bytes = generate_fig3c_122sgc()
    s9 = slide7.shapes[9]
    s9.part.related_part(s9._element.blipFill.blip.rEmbed)._blob = fig3c_bytes

    # Strip bottom caption bars from all slides
    for slide in prs.slides:
        for shape in list(slide.shapes):
            if shape.has_text_frame:
                txt = shape.text.strip()
                if txt.startswith("Scheme ") or txt.startswith("Fig. ") or txt.startswith("Fig "):
                    shape._element.getparent().remove(shape._element)

    tmp_dir = "/tmp/eq_pptx_render"
    os.makedirs(tmp_dir, exist_ok=True)
    cleaned_pptx = os.path.join(tmp_dir, "EQ_figures_cleaned.pptx")
    prs.save(cleaned_pptx)
    subprocess.run(["soffice", "--headless", "--convert-to", "pdf", "--outdir", tmp_dir, cleaned_pptx], check=True)
    cleaned_pdf = os.path.join(tmp_dir, "EQ_figures_cleaned.pdf")
    subprocess.run(["pdftoppm", "-png", "-r", "350", "-f", "1", "-l", "1", cleaned_pdf, os.path.join(tmp_dir, "s1")], check=True)
    subprocess.run(["pdftoppm", "-png", "-r", "350", "-f", "7", "-l", "7", cleaned_pdf, os.path.join(tmp_dir, "s7")], check=True)

    for prefix, out_name in [("s1", "figS1_workflow.png"), ("s7", "fig3_phylogenomics.png")]:
        matches = sorted(Path(tmp_dir).glob(f"{prefix}-*.png"))
        assert matches, f"No rendered PNG for {prefix}"
        img = Image.open(matches[0]).convert("RGB")
        bg = Image.new("RGB", img.size, (255, 255, 255))
        bbox = ImageChops.difference(img, bg).getbbox()
        if bbox:
            pad = 25
            img = img.crop((max(0, bbox[0] - pad), max(0, bbox[1] - pad),
                            min(img.width, bbox[2] + pad), min(img.height, bbox[3] + pad)))
        out_png = os.path.join(OUT, out_name)
        img.save(out_png, dpi=(350, 350))
        print(f"Saved {out_png} ({img.size})")


if __name__ == "__main__":
    # Data-driven figures (always regenerated from tables in this repository)
    generate_fig3c_122sgc()
    generate_fig6_phylo_and_pangenome()
    generate_fig7_sulfur()
    generate_fig9_plasmid_and_crossfeeding()
    generate_figS1_chemistry()
    generate_figS5_endemicity()
    generate_figS6_genus_bgc()
    generate_figS8b_mobilome()
    generate_figS9_genus_sulfur()

    # PPTX-derived panels when source PPTX is available
    pptx = find_pptx()
    if pptx:
        build_fig5_subsystems(pptx)
        build_fig8_pathways(pptx)
        try:
            import pptx as _pptx  # noqa: F401
            process_pptx_workflow_and_fig3(pptx)
        except ImportError:
            print("python-pptx not installed; skipping Slide 1 / Slide 7 PPTX re-render", file=sys.stderr)
