#!/usr/bin/env python3
"""
Generate and clean all figures for the Empty Quarter aquatic culturomics manuscript.
- Fixes 'Relatvie abundance (%)' typo in Fig. 1e
- Fixes '16s' -> '16S' and full-width parentheses in Scheme 1 (Suppl. Fig. S1)
- Regenerates Fig. 3c from the canonical 211-genome / 122-SGC dRep run211 + Table S10 data
- Fixes wrapped N=131 / N=80 labels in Fig. 3b
- Removes baked-in PowerPoint slide captions from all slides and exports 350-DPI cropped PNGs & PDFs
- Regenerates clean vector PDFs for:
  * Phylogenetic trait conservation + Fritz-Purvis D (fig_phylo_trait.pdf)
  * Site 59 strain pangenome core/accessory matrix (fig_strain_pangenome.pdf)
  * Combined Fig. 6: Phylogenetic trait conservation + Site 59 strain pangenome (fig6_phylo_pangenome.pdf)
  * Shared ~234 kb Allorhizobium rbcL + [NiFe]-hydrogenase megaplasmid synteny (fig_megaplasmid.pdf)
  * Site 60 SMETANA metabolic cross-feeding network + community MRO (fig_crossfeeding.pdf)
  * Dual sequence-structure annotation coverage + length distributions (fig_dark_matter.pdf)
  * GTDB R226 best-hit ANI distribution & endemicity breakdown (fig_endemicity.pdf)
  * Anti-phage defense repertoire across sites and classes (fig_mobilome.pdf)
  * Suppl. Fig. S4 genus-level BGC distribution (figS_genus_bgc.pdf)
"""

import csv
import io
import os
import re
import subprocess
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrow, FancyBboxPatch, Patch, Rectangle
import networkx as nx
import numpy as np
import pandas as pd
from PIL import Image, ImageChops, ImageDraw, ImageFont

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "figures", "clean")
os.makedirs(OUT, exist_ok=True)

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


def fix_fig1e_image(blob: bytes) -> bytes:
    """Fix 'Relatvie abundance (%)' -> 'Relative abundance (%)' on the 1674x1494 PNG."""
    img = Image.open(io.BytesIO(blob)).convert("RGBA")
    draw = ImageDraw.Draw(img)
    # Erase the vertical text 'Relatvie abundance (%)' at x=50..165, y=260..1020
    draw.rectangle([50, 260, 165, 1020], fill=(255, 255, 255, 255))
    # Render 'Relative abundance (%)' vertically at the same size and position
    font_paths = [
        "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
    ]
    font = None
    for fp in font_paths:
        if os.path.exists(fp):
            font = ImageFont.truetype(fp, 66)
            break
    if font is None:
        font = ImageFont.load_default()

    txt_img = Image.new("RGBA", (800, 120), (255, 255, 255, 0))
    tdraw = ImageDraw.Draw(txt_img)
    tdraw.text((10, 15), "Relative abundance (%)", fill=(0, 0, 0, 255), font=font)
    rot = txt_img.rotate(90, expand=True)
    img.paste(rot, (62, 235), rot)
    buf = io.BytesIO()
    img.save(buf, format="PNG")
    return buf.getvalue()


def generate_fig3c_122sgc() -> bytes:
    """Regenerate Fig. 3c (1950x2040 px) with canonical 122-SGC run211 + Table S10 data."""
    # Exact canonical 122-SGC numbers computed from run211/Cdb.csv + Wdb.csv + Table S10
    # Class order matching original Fig. 3c top-to-bottom:
    classes = [
        ("Gammaproteobacteria", 9, 13, 11),  # 33 total (27.0%)
        ("Bacilli", 1, 4, 37),               # 42 total (34.4%)
        ("Alphaproteobacteria", 2, 28, 0),   # 30 total (24.6%)
        ("Bacteroidia", 0, 6, 1),            # 7 total (5.7%)
        ("Actinomycetes", 0, 1, 5),          # 6 total (4.9%)
        ("Bradymonadia", 0, 2, 0),           # 2 total (1.6%)
        ("Rhodothermia", 0, 2, 0),           # 2 total (1.6%)
    ]
    # Habitat order matching original Fig. 3c top-to-bottom:
    habitats = [
        ("Site 60_BF", 3, 16, 11),           # 30 total (24.6%)
        ("Site 60_Sed", 2, 0, 1),            # 3 total (2.5%)
        ("Site 60_SW", 2, 15, 1),            # 18 total (14.8%)
        ("Site 59_Soil", 1, 8, 18),          # 27 total (22.1%)
        ("Site 59_Sed", 1, 15, 19),          # 35 total (28.7%)
        ("Site 59_SW", 3, 2, 4),             # 9 total (7.4%)
    ]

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
        ax_stack.barh(y, p_both, height=h, color=c_both, edgecolor="#333333", linewidth=0.6, label="Both WGS and MAG")
        ax_stack.barh(y, p_mag, left=p_both, height=h, color=c_mag, edgecolor="#333333", linewidth=0.6, label="MAG")
        ax_stack.barh(y, p_wgs, left=p_both + p_mag, height=h, color=c_wgs, edgecolor="#333333", linewidth=0.6, label="WGS")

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

    ax_c_s = fig.add_subplot(gs[0, 0])
    ax_c_t = fig.add_subplot(gs[0, 1])
    draw_block(ax_c_s, ax_c_t, classes, "Taxonomy (Class)")

    ax_h_s = fig.add_subplot(gs[1, 0])
    ax_h_t = fig.add_subplot(gs[1, 1])
    draw_block(ax_h_s, ax_h_t, habitats, "Habitats")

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
    return out_bytes


def recursive_fix_slide1_text(shape):
    if shape.shape_type == 6:  # GROUP
        for s in shape.shapes:
            recursive_fix_slide1_text(s)
    elif shape.has_text_frame:
        for para in shape.text_frame.paragraphs:
            for run in para.runs:
                if "16s" in run.text:
                    run.text = run.text.replace("16s", "16S")
                if "（" in run.text or "）" in run.text:
                    run.text = (
                        run.text.replace("（ ", "(")
                        .replace("（", "(")
                        .replace(" ）", ")")
                        .replace("）", ")")
                        .replace("GC con, contigs NO", "GC content, contig count")
                    )


def process_pptx_and_crop():
    from pptx import Presentation
    from pptx.util import Inches, Pt
    prs = Presentation(os.path.join(ROOT, "source", "tiannyu-2026-10-18", "EQ paper main figures.pptx"))

    # 1. Fix Slide 1 text
    for s in prs.slides[0].shapes:
        recursive_fix_slide1_text(s)

    # 2. Fix Slide 2 Fig. 1e typo ('Relatvie' -> 'Relative')
    slide2_sub0 = prs.slides[1].shapes[0].shapes[0]
    fixed_1e = fix_fig1e_image(slide2_sub0.image.blob)
    slide2_sub0._element.blipFill.blip.rEmbed  # replace part blob
    slide2_sub0.part.related_part(slide2_sub0._element.blipFill.blip.rEmbed)._blob = fixed_1e

    # 3. Fix Slide 7 Fig. 3b wrapped text boxes (N=131, N=80) and replace Fig. 3c with 122-SGC image
    slide7 = prs.slides[6]
    for s in slide7.shapes:
        if s.has_text_frame:
            t = s.text.strip()
            if t in ("N=131", "N=80"):
                s.width = Inches(1.15)
                s.left = s.left - Inches(0.15)
    fig3c_bytes = generate_fig3c_122sgc()
    s9 = slide7.shapes[9]
    s9.part.related_part(s9._element.blipFill.blip.rEmbed)._blob = fig3c_bytes

    # 4. Fix Slide 12 top rectangle overlapping top axis spine
    slide12 = prs.slides[11]
    for s in slide12.shapes:
        if s.shape_type == 1:  # AUTO_SHAPE
            s.height = Inches(0.32)
            s.top = Inches(0.05)

    # 5. Add clean 'a' and 'b' panel labels to Slide 14 (Fig. 7)
    slide14 = prs.slides[13]
    for lbl, lx, ly in [("a", 0.02, 0.02), ("b", 0.02, 3.48), ("c", 7.12, 0.02)]:
        tb = slide14.shapes.add_textbox(Inches(lx), Inches(ly), Inches(0.4), Inches(0.4))
        p = tb.text_frame.paragraphs[0]
        r = p.add_run()
        r.text = lbl
        r.font.bold = True
        r.font.size = Pt(18)

    # 6. Strip all bottom caption bars ('Scheme 1 | ...', 'Fig. X | ...')
    for i, slide in enumerate(prs.slides, 1):
        to_remove = []
        for shape in slide.shapes:
            if shape.has_text_frame:
                txt = shape.text.strip()
                if txt.startswith("Scheme ") or txt.startswith("Fig. ") or txt.startswith("Fig "):
                    to_remove.append(shape)
        for shape in to_remove:
            sp = shape._element
            sp.getparent().remove(sp)

    cleaned_pptx = os.path.join(OUT, "EQ_figures_cleaned.pptx")
    prs.save(cleaned_pptx)
    subprocess.run(
        ["soffice", "--headless", "--convert-to", "pdf", "--outdir", OUT, cleaned_pptx],
        check=True,
    )
    cleaned_pdf = os.path.join(OUT, "EQ_figures_cleaned.pdf")
    subprocess.run(
        ["pdftoppm", "-png", "-r", "350", cleaned_pdf, os.path.join(OUT, "slide")],
        check=True,
    )

    # Map slide number to output basename
    slide_map = {
        1: "figS1_workflow",
        2: "fig1_environment",
        3: "figS2_chemistry",
        4: "figS3_alphadiv_unifrac",
        5: "fig2_cultivation",
        6: "figS4_sample_venn",
        7: "fig3_phylogenomics",
        8: "fig4_bgc",
        9: "figS7_bgc_fine",
        10: "figS8a_subsystem_pcoa",
        11: "fig5_subsystems",
        12: "fig7_sulfur",
        13: "figS9_genus_sulfur",
        14: "fig8_pathways",
        15: "fig_slide15_old",
    }

    for idx, name in slide_map.items():
        raw_png = os.path.join(OUT, f"slide-{idx:02d}.png")
        if not os.path.exists(raw_png):
            raw_png = os.path.join(OUT, f"slide-{idx}.png")
        img = Image.open(raw_png).convert("RGB")
        bg = Image.new("RGB", img.size, (255, 255, 255))
        diff = ImageChops.difference(img, bg)
        bbox = diff.getbbox()
        if bbox:
            pad = 25
            x0 = max(0, bbox[0] - pad)
            y0 = max(0, bbox[1] - pad)
            x1 = min(img.width, bbox[2] + pad)
            y1 = min(img.height, bbox[3] + pad)
            img = img.crop((x0, y0, x1, y1))
        out_png = os.path.join(OUT, f"{name}.png")
        img.save(out_png, dpi=(350, 350))
        print(f"Saved cropped {out_png} ({img.size})")


def generate_fig6_phylo_and_pangenome():
    """Regenerate Fig. 6: Phylogenetic trait test (a, b) + Site 59 strain pangenome matrix (c)."""
    # Load trait stats
    stats_df = pd.read_csv(os.path.join(ROOT, "analyses-ibex", "12_phylo_trait", "stats_results.tsv"), sep="\t")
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

    # BH correction over the ten finite phylogenetic tests; keep NA tests excluded.
    finite = pd.to_numeric(stats_df["phyloglm_p"], errors="coerce").dropna().sort_values()
    assert len(finite) == 10
    adjusted = np.minimum.accumulate((finite.values * len(finite) / np.arange(1, len(finite)+1))[::-1])[::-1]
    stats_df["phyloglm_q"] = pd.Series(np.minimum(adjusted, 1.0), index=finite.index)

    # Load strain pangenome data
    src = os.path.join(ROOT, "analyses-ibex", "05_strain_pangenome", "ALL_function_summary.tsv")
    genera_info = [
        ("Salinivibrio", 12),
        ("Halomonas", 9),
        ("Vreelandella", 8),
        ("Idiomarina", 10),
        ("Marinobacter", 5),
    ]
    translesion = ["recA", "lexA", "dinB", "umuC", "umuD", "imuB"]
    ectoine = ["ectA", "ectB", "ectC"]
    row_genes = translesion + ectoine
    row_labels = {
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
    data = defaultdict(lambda: defaultdict(float))
    with open(src) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["category"] not in {"translesion", "osmo_ectoine"}:
                continue
            g = r["genus"]
            bg = re.sub(r"_\d+$", "", r["gene"])
            try:
                pct = float(r["pct"])
            except ValueError:
                continue
            if pct > data[g][bg]:
                data[g][bg] = pct

    M = np.zeros((len(row_genes), len(genera_info)))
    for j, (g, _) in enumerate(genera_info):
        for i, gene in enumerate(row_genes):
            M[i, j] = data[g].get(gene, 0.0)

    fig = plt.figure(figsize=(14.5, 5.4))
    gs = fig.add_gridspec(
        1, 3, width_ratios=[1.25, 1.15, 1.45], wspace=0.42,
        left=0.12, right=0.95, top=0.88, bottom=0.16
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])

    # Panel a: ordinary vs phylogenetic logistic regression (-log10 p)
    glm_Order = [
        "kdp_potassium", "ectoine", "cysteate", "hyd_nife",
        "t4ss_conj", "nir_denit", "sox_thiosulf", "taurine_dox"
    ]
    sub_a = stats_df.set_index("trait").loc[glm_Order[::-1]]
    ya = np.arange(len(glm_Order))
    p_ord = -np.log10(sub_a["glm_p"].astype(float).values)
    p_phy = -np.log10(sub_a["phyloglm_q"].astype(float).values)

    for idx, tr in enumerate(sub_a.index):
        col = "#888c94"
        lw = 1.8
        ax_a.plot([p_phy[idx], p_ord[idx]], [ya[idx], ya[idx]], color=col, lw=lw, zorder=2)
        ax_a.scatter([p_ord[idx]], [ya[idx]], color="#2b2d30", s=58, zorder=4)
        ax_a.scatter([p_phy[idx]], [ya[idx]], facecolor="white", edgecolor=col, s=58, linewidth=2.0, zorder=5)

    sig_x = -np.log10(0.05)
    ax_a.axvline(sig_x, color="#444444", ls="--", lw=1.0, zorder=1)
    ax_a.text(sig_x + 0.12, 0.35, "p or q = 0.05", fontsize=8.0, color="#444444", va="bottom", ha="left")
    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([trait_labels[t] for t in sub_a.index], fontsize=9.0)
    ax_a.set_xlabel("Site effect ($-\log_{10}$ p or q)", fontsize=9.5)
    ax_a.set_xlim(-0.35, 8.0)
    ax_a.set_ylim(-0.6, len(glm_Order) - 0.3)
    ax_a.set_title("Site effect under phylogenetic correction", fontsize=10.2, fontweight="bold", pad=10)
    for sp in ["top", "right"]:
        ax_a.spines[sp].set_visible(False)
    leg_a = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#2b2d30", markersize=7, label="Ordinary GLM"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="white", markeredgecolor="#888c94", markeredgewidth=1.8, markersize=7, label="Phylogenetic GLM (BH q)"),
    ]
    ax_a.legend(handles=leg_a, loc="lower right", frameon=True, framealpha=0.9, edgecolor="none", fontsize=8.0)
    ax_a.text(-0.26, 1.05, "a", transform=ax_a.transAxes, fontsize=13, fontweight="bold", va="top")

    # Panel b: Fritz-Purvis D
    d_order = [
        "t4ss_conj", "nir_denit", "hyd_nife", "cysteate", "sox_thiosulf",
        "kdp_potassium", "ectoine", "taurine_dox", "umuC_tls", "rubisco_cbb", "nif_nitrogenase"
    ]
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

    # Panel c: Site 59 strain pangenome matrix
    cmap = plt.get_cmap("cividis")
    im = ax_c.imshow(M, aspect="auto", cmap=cmap, norm=Normalize(vmin=0, vmax=1))
    for i in range(len(row_genes)):
        for j in range(len(genera_info)):
            v = M[i, j]
            is_core = v >= 0.95
            if is_core:
                ax_c.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, edgecolor="#d62728", linewidth=2.2, zorder=5))
            txt = "-" if v == 0 else f"{v:.2f}"
            ax_c.text(j, i, txt, ha="center", va="center", fontsize=8.0, color="white" if v < 0.55 else "black", fontweight="bold" if is_core else "normal")
    ax_c.set_xticks(range(len(genera_info)))
    ax_c.set_xticklabels([f"{g}\n(n={n})" for g, n in genera_info], fontsize=8.0, fontweight="bold", rotation=20, ha="right")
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
    core_handle = Rectangle((0, 0), 1, 1, fill=False, edgecolor="#d62728", linewidth=2.2)
    ax_c.legend([core_handle], [r"Core ($\geq 0.95$)"], loc="upper right", bbox_to_anchor=(1.0, -0.20), frameon=False, fontsize=8.0)
    ax_c.text(-0.24, 1.05, "c", transform=ax_c.transAxes, fontsize=13, fontweight="bold", va="top")

    out_pdf = os.path.join(OUT, "fig6_phylo_pangenome.pdf")
    out_png = os.path.join(OUT, "fig6_phylo_pangenome.png")
    fig.savefig(out_pdf, bbox_inches="tight")
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved", out_pdf)


def generate_fig9_plasmid_and_crossfeeding():
    """Regenerate Fig. 9: Megaplasmid synteny (a, b, c) + Site 60 SMETANA cross-feeding & MRO (d, e)."""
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

    # Exact relative offsets (bp from cbbM start) of the conserved 8-gene cbb operon
    # and 21-gene [NiFe]-hydrogenase structural + hypABCDEF maturation supercluster
    cbb_offsets = {-6300, -5246, -4198, -3314, -1304, -1128, 1800}
    hyd_offsets = {
        2609, 3553, 5268, 6370, 8176, 8897, 9511, 10164, 10631, 11077,
        11922, 12143, 12658, 13763, 14104, 14965, 17212, 17436, 18596, 19664, 21349
    }

    fig = plt.figure(figsize=(14.0, 10.6))
    gs_top = gridspec.GridSpec(
        2, 2, figure=fig, width_ratios=[4.0, 1.05], height_ratios=[2.4, 1.35],
        wspace=0.20, hspace=0.38, left=0.06, right=0.97, top=0.95, bottom=0.48
    )
    ax_a = fig.add_subplot(gs_top[0, 0])
    ax_c = fig.add_subplot(gs_top[0, 1])
    ax_b = fig.add_subplot(gs_top[1, 0])

    gs_bot = gridspec.GridSpec(
        1, 2, figure=fig, width_ratios=[2.35, 1.15],
        wspace=0.26, left=0.04, right=0.97, top=0.39, bottom=0.05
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
        L = int(rows[-1]["end"])
        xs, xe = (0 - rbcl_s) / 1000.0, (L - rbcl_s) / 1000.0
        ax_a.plot([xs, xe], [y, y], color="#cccccc", lw=1.0, zorder=1)
        for r in rows:
            s, e, strand = int(r["start"]), int(r["end"]), int(r["strand"])
            rel_s = s - rbcl_s
            cat, _ = classify(r)
            if rel_s in cbb_offsets:
                cat = "cbb"
            elif rel_s in hyd_offsets:
                cat = "hyd"
            x0, x1 = rel_s / 1000.0, (e - rbcl_s) / 1000.0
            col = (
                OI["vermillion"] if cat == "rbcl"
                else (OI["orange"] if cat == "cbb"
                      else (OI["blue"] if cat == "hyd"
                            else ("#8a8a8a" if cat == "annot" else "#d9d9d9")))
            )
            z = 6 if cat == "rbcl" else (5.5 if cat == "cbb" else (5 if cat == "hyd" else (3 if cat == "annot" else 2)))
            length = x1 - x0
            xstart, dx = (x0, length) if strand >= 0 else (x1, -length)
            ax_a.add_patch(
                FancyArrow(
                    xstart, y, dx, 0, width=arrow_h * 0.62, head_width=arrow_h,
                    head_length=min(abs(length) * 0.6, 1.6), length_includes_head=True,
                    color=col, lw=0.6 if cat == "rbcl" else 0.25,
                    edgecolor="black" if cat == "rbcl" else col, zorder=z
                )
            )
            for k in kos(r.get("annotation_accessions")):
                ko_pos[i][k].append((x0 + x1) / 2.0)
        ax_a.text(xs - 5, y + 0.33, label, ha="left", va="bottom", fontsize=9.8, fontweight="bold")
        ax_a.text(xs - 5, y + 0.14, f"{contig} | {L/1000:.1f} kb plasmid", ha="left", va="bottom", fontsize=7.8, color="#555555")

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
    ax_a.set_ylim(-1.22, n - 0.05 + 0.58)
    ax_a.set_yticks([])
    ax_a.set_xlabel("Position relative to cbbM start (kb)", fontsize=9.5)
    ax_a.set_title("Shared ~234 kb cbbM-[NiFe]-hydrogenase plasmid across three Site 60 Allorhizobium genomes", fontsize=10.8, fontweight="bold", pad=8)
    for sp in ["top", "right", "left"]:
        ax_a.spines[sp].set_visible(False)
    ax_a.legend(
        handles=[
            Patch(facecolor=OI["vermillion"], edgecolor="black", label="cbbM (Form II RuBisCO)"),
            Patch(facecolor=OI["orange"], label="CBB operon (cbbR, fbp, prkB, tktB, pgk, fbaA, rpe)"),
            Patch(facecolor=OI["blue"], label="[NiFe]-hydrogenase & hypABCDEF cluster"),
            Patch(facecolor="#8a8a8a", label="Other annotated CDS"),
            Patch(facecolor="#d9d9d9", label="Hypothetical CDS"),
        ],
        loc="lower right", ncol=2, fontsize=7.5, frameon=True, framealpha=0.92, edgecolor="none"
    )
    ax_a.text(-0.06, 1.06, "a", transform=ax_a.transAxes, fontsize=13, fontweight="bold", va="top")

    # --- Panel b: Zoom on complete cbb + [NiFe]-hydrogenase supercluster (-6.8 to +23.2 kb) ---
    rows0, rbcl_s0 = track_data[0][2], track_data[0][3]
    win_l, win_r = -6800, 23200
    ax_b.plot([win_l / 1000, win_r / 1000], [0, 0], color="#cccccc", lw=1.2, zorder=1)
    offset_labels = {
        -6300: ("cbbR", 0.0, 0.34, "top"),
        -5246: ("fbp", 0.0, -0.36, "bot"),
        -4198: ("prkB", 0.0, 0.34, "top"),
        -3314: ("tktB", 0.0, -0.36, "bot"),
        -1304: ("pgk", -0.1, 0.34, "top"),
        -1128: ("fbaA", 0.1, -0.36, "bot"),
        0: ("cbbM", 0.0, 0.36, "top"),
        1800: ("rpe", 0.0, -0.36, "bot"),
        2609: ("hupS", -0.1, 0.34, "top"),
        3553: ("hyaB", 0.0, -0.36, "bot"),
        5268: ("hoxK", 0.0, 0.34, "top"),
        6370: ("hoxL", 0.0, -0.36, "bot"),
        8176: ("hupC", 0.0, 0.34, "top"),
        8897: ("hyaD", 0.0, -0.36, "bot"),
        9511: ("hupE", 0.0, 0.34, "top"),
        10164: ("hypC", 0.0, -0.36, "bot"),
        10631: ("hyaE", 0.0, 0.34, "top"),
        11077: ("hupH", 0.0, -0.36, "bot"),
        12143: ("hybE", 0.0, 0.34, "top"),
        13763: ("hypA", -0.1, 0.34, "top"),
        14104: ("hypB", 0.1, -0.36, "bot"),
        14965: ("hypF", 0.0, 0.34, "top"),
        17436: ("hypD", 0.0, -0.36, "bot"),
        18596: ("hypE", 0.0, 0.34, "top"),
        21349: ("hupR1", 0.0, 0.34, "top"),
    }
    for r in rows0:
        s, e, strand = int(r["start"]), int(r["end"]), int(r["strand"])
        rel_s = s - rbcl_s0
        if rel_s < win_l or rel_s > win_r:
            continue
        cat, _ = classify(r)
        if rel_s in cbb_offsets:
            cat = "cbb"
        elif rel_s in hyd_offsets:
            cat = "hyd"
        x0, x1 = rel_s / 1000.0, (e - rbcl_s0) / 1000.0
        col = (
            OI["vermillion"] if cat == "rbcl"
            else (OI["orange"] if cat == "cbb"
                  else (OI["blue"] if cat == "hyd"
                        else ("#8a8a8a" if cat == "annot" else "#d9d9d9")))
        )
        length = x1 - x0
        xstart, dx = (x0, length) if strand >= 0 else (x1, -length)
        ax_b.add_patch(
            FancyArrow(
                xstart, 0, dx, 0, width=0.28, head_width=0.45,
                head_length=min(abs(length) * 0.55, 0.35), length_includes_head=True,
                color=col, edgecolor="black", linewidth=0.45, zorder=5
            )
        )
        if rel_s in offset_labels:
            lbl, xoff, yoff, pos_tag = offset_labels[rel_s]
            va_val = "bottom" if pos_tag == "top" else "top"
            ax_b.text(
                (x0 + x1) / 2 + xoff, yoff, lbl, ha="center", va=va_val,
                fontsize=7.6, fontstyle="italic",
                fontweight="bold" if lbl in {"cbbM", "prkB", "hoxL", "hypF"} else "normal",
                color=OI["vermillion"] if cat == "rbcl" else ("#8a4500" if cat == "cbb" else "#10467a")
            )
    ax_b.set_xlim(-7.2, 23.6)
    ax_b.set_ylim(-0.92, 1.05)
    ax_b.set_yticks([])
    ax_b.set_xlabel("Position relative to cbbM start on MR60-2 plasmid (kb; 89.1-118.2 kb)", fontsize=9.2)
    ax_b.set_title("Conserved 8-gene CBB operon (cbbR-rpe) and 21-gene [NiFe]-hydrogenase/hypABCDEF supercluster", fontsize=9.8, fontweight="bold", pad=6)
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

    # --- Panel d: SMETANA cross-feeding network ---
    cw_path = os.path.join(ROOT, "analyses-ibex", "00_crosswalk", "drep_reconcile", "crosswalk.tsv")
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
        "osmolyte": OI["purple"],
        "metal": OI["vermillion"],
        "cofactor": OI["green"],
        "redox": OI["blue"],
        "amino acid / S": OI["orange"],
        "other": "#bdbdbd",
    }
    hab_color = {"surfacewater": OI["skyblue"], "sediment": OI["orange"], "biofilm": OI["green"]}
    highlight = {"41_MR60-2-filled", "14_MR60-28-filled"}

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
        Patch(facecolor="white", edgecolor="black", linewidth=2.6, label="RuBisCO/Sox Allorhizobium donor"),
    ]
    cls_leg = [
        Line2D([0], [0], color=class_color[c], lw=2.8, label=lbl)
        for c, lbl in [
            ("osmolyte", "Osmolyte (L-proline)"),
            ("metal", "Metal (Fe$^{2+}$)"),
            ("cofactor", "Cofactor (heme)"),
            ("redox", "Redox (H$_2$O$_2$)"),
            ("amino acid / S", "Amino acid / S (L-Cys)"),
            ("other", "Other metabolites"),
        ]
    ]
    leg1 = ax_d.legend(handles=hab_leg, loc="upper left", bbox_to_anchor=(-0.08, 1.02), fontsize=7.4, frameon=True, framealpha=0.92, edgecolor="#cccccc", title="Microhabitat", title_fontsize=7.8)
    ax_d.add_artist(leg1)
    ax_d.legend(handles=cls_leg, loc="lower left", bbox_to_anchor=(-0.08, -0.02), fontsize=7.4, frameon=True, framealpha=0.92, edgecolor="#cccccc", title="Exchanged metabolite class", title_fontsize=7.8)
    ax_d.set_xlim(-1.75, 1.52)
    ax_d.text(-0.06, 1.05, "d", transform=ax_d.transAxes, fontsize=13, fontweight="bold", va="top")

    # --- Panel e: Community MRO ---
    mro = [
        ("Site 59", "Salt crust", 0.786),
        ("Site 59", "Sediment", 0.752),
        ("Site 59", "Soil", 0.861),
        ("Site 59", "Surface water", 0.764),
        ("Site 60", "Biofilm", 0.773),
        ("Site 60", "Sediment", 0.763),
        ("Site 60", "Surface water", 0.777),
    ]
    site_col = {"Site 59": OI["vermillion"], "Site 60": OI["blue"]}
    ypos = np.arange(len(mro))[::-1]
    vals = [v for _, _, v in mro]
    ax_e.barh(ypos, vals, color=[site_col[s] for s, _, _ in mro], edgecolor="black", linewidth=0.6, height=0.64)
    for y, v in zip(ypos, vals):
        ax_e.text(v + 0.005, y, f"{v:.3f}", va="center", ha="left", fontsize=8.4)
    ax_e.set_yticks(ypos)
    ax_e.set_yticklabels([f"{s} {h}" for s, h, _ in mro], fontsize=8.6)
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
    ax_e.text(-0.24, 1.05, "e", transform=ax_e.transAxes, fontsize=13, fontweight="bold", va="top")

    out_pdf = os.path.join(OUT, "fig9_plasmid_crossfeeding.pdf")
    out_png = os.path.join(OUT, "fig9_plasmid_crossfeeding.png")
    fig.savefig(out_pdf, bbox_inches="tight")
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved", out_pdf)


def generate_fig10_dark_matter():
    """Regenerate Fig. 10 (formerly Fig. 8): Dual sequence-structure annotation & length QC."""
    fig = plt.figure(figsize=(15.0, 4.9))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.22, 1.85, 1.30], wspace=0.38, left=0.02, right=0.98, top=0.86, bottom=0.14)
    ax_a = fig.add_subplot(gs[0, 0])
    gs_b = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0, 1], wspace=0.12)
    ax_b1 = fig.add_subplot(gs_b[0, 0])
    ax_b2 = fig.add_subplot(gs_b[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])

    # --- Panel a: Clean vector schematic of dual sequence-structure pipeline ---
    ax_a.set_xlim(0, 10)
    ax_a.set_ylim(0, 10)
    ax_a.axis("off")

    boxes = [
        (0.4, 8.3, 9.2, 1.15, "#2b5c8f", "white", "Genome Catalog (211 Genomes)\n124 Isolate WGS  |  87 Enrichment MAGs"),
        (0.4, 6.4, 9.2, 1.15, "#d97a2b", "white", "Non-redundant Protein Families\n243,591 WGS  |  255,763 MAG"),
        (0.1, 3.2, 4.6, 2.2, "#4f8c5a", "white", "Sequence Homology\nBakta / eggNOG / Pfam\nDiamond & HMMER"),
        (5.3, 3.2, 4.6, 2.2, "#6c558f", "white", "Structural Homology (WGS)\nProstT5 3Di Translation\nFoldseek vs. AFDB50"),
        (0.4, 0.6, 9.2, 1.5, "#f0f2f5", "#222222", "Four-Quadrant Classification\nBoth | Sequence only | Structure match | Neither"),
    ]
    for x, y, w, h, fc, tc, txt in boxes:
        ax_a.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.16", facecolor=fc, edgecolor="#333333", linewidth=1.0))
        ax_a.text(x + w / 2, y + h / 2, txt, ha="center", va="center", color=tc, fontsize=6.8, fontweight="bold")

    arrows = [
        (5.0, 8.25, 0, -0.60),
        (3.5, 6.35, -1.0, -0.85),
        (6.5, 6.35, 1.0, -0.85),
        (2.5, 3.15, 1.2, -0.90),
        (7.5, 3.15, -1.2, -0.90),
    ]
    for ax0, ay0, adx, ady in arrows:
        ax_a.annotate("", xy=(ax0 + adx, ay0 + ady), xytext=(ax0, ay0), arrowprops=dict(arrowstyle="->", lw=1.4, color="#333333"))
    ax_a.set_title("Dual sequence-structure workflow", fontsize=10.5, fontweight="bold", pad=10)
    ax_a.text(-0.02, 1.06, "a", transform=ax_a.transAxes, fontsize=13, fontweight="bold", va="top")

    # --- Panel b: Pie charts for WGS (dual sequence+structure) and MAG (sequence homology) ---
    cols_q = {
        "Both": "#88b888",
        "Structure only": "#7194b8",
        "Sequence only": "#de9576",
        "Neither": "#b491b0",
    }
    wgs_counts = [114134, 42890, 26152, 60415]
    ax_b1.pie(
        wgs_counts, colors=[cols_q["Both"], cols_q["Structure only"], cols_q["Sequence only"], cols_q["Neither"]],
        startangle=95, counterclock=False, wedgeprops=dict(edgecolor="white", linewidth=1.8)
    )
    ax_b1.text(0.42, 0.15, "Both\n114,134\n(46.9%)", ha="center", va="center", fontsize=7.3, fontweight="bold", color="#1a1a1a")
    ax_b1.text(-0.05, -0.62, "AFDB50 structure\n42,890 (17.6%)", ha="center", va="center", fontsize=7.0, fontweight="bold", color="#1a1a1a")
    ax_b1.text(-0.56, -0.22, "Seq. only\n26,152\n(10.7%)", ha="center", va="center", fontsize=7.0, fontweight="bold", color="#1a1a1a")
    ax_b1.text(-0.42, 0.42, "Neither\n60,415\n(24.8%)", ha="center", va="center", fontsize=7.3, fontweight="bold", color="#1a1a1a")
    ax_b1.set_title("Isolate WGS\n(243,591 families)", fontsize=10.2, fontweight="bold", pad=6)
    ax_b1.text(-0.08, 1.06, "b", transform=ax_b1.transAxes, fontsize=13, fontweight="bold", va="top")

    mag_counts = [93855, 161908]
    ax_b2.pie(
        mag_counts, colors=[cols_q["Sequence only"], cols_q["Neither"]],
        startangle=-15, counterclock=False, wedgeprops=dict(edgecolor="white", linewidth=1.8)
    )
    ax_b2.text(-0.18, -0.45, "Sequence homology\n93,855 (36.7%)", ha="center", va="center", fontsize=7.4, fontweight="bold", color="#1a1a1a")
    ax_b2.text(0.05, 0.42, "Unannotated\n161,908 (63.3%)", ha="center", va="center", fontsize=7.4, fontweight="bold", color="#1a1a1a")
    ax_b2.text(
        0.0, -1.18, "(Foldseek restricted to\n337 singleton queries)",
        ha="center", va="top", fontsize=6.9, color="#444444",
        bbox=dict(boxstyle="round,pad=0.20", facecolor="#f7f7f7", edgecolor="#bbbbbb", lw=0.7)
    )
    ax_b2.set_title("Enrichment MAGs\n(255,763 families)", fontsize=10.2, fontweight="bold", pad=6)

    # --- Panel c: Length stratification of Structure-only and Unannotated subsets ---
    # Exact verified numbers from provenance/review-loop/07-revision-round3/structural-qc/summary.json:
    # WGS structure-only (42,890): <100 aa = 2,966 (6.9%), >=100 aa = 39,924 (93.1%), median = 275 aa
    # WGS unannotated (60,415): <100 aa = 13,350 (22.1%), >=100 aa = 47,065 (77.9%), median = 218 aa
    # MAG structure-only (306): <100 aa = 38 (12.4%), >=100 aa = 268 (87.6%), median = 199 aa
    # MAG unannotated (161,602): <100 aa = 23,215 (14.4%), >=100 aa = 138,387 (85.6%), median = 237 aa
    cats = [
        ("WGS Structure only\n(n = 42,890)", 93.1, 6.9, "275 aa"),
        ("WGS Unannotated\n(n = 60,415)", 77.9, 22.1, "218 aa"),
        ("MAG Structure only\n(n = 306)", 87.6, 12.4, "199 aa"),
        ("MAG Unannotated\n(n = 161,602)", 85.6, 14.4, "237 aa"),
    ]
    y_c = np.arange(len(cats))[::-1]
    ge100 = np.array([c[1] for c in cats])
    lt100 = np.array([c[2] for c in cats])
    bar_h = 0.56
    ax_c.barh(y_c, ge100, height=bar_h, color="#2b5c8f", edgecolor="black", lw=0.6, label=r"$\geq 100$ aa")
    ax_c.barh(y_c, lt100, left=ge100, height=bar_h, color="#d97a2b", edgecolor="black", lw=0.6, label="< 100 aa")
    for yi, g100, l100, med in zip(y_c, ge100, lt100, [c[3] for c in cats]):
        ax_c.text(g100 / 2, yi, f"{g100:.1f}%", va="center", ha="center", fontsize=7.6, color="white", fontweight="bold")
        if l100 > 22:
            ax_c.text(g100 + l100 / 2, yi, f"{l100:.1f}%", va="center", ha="center", fontsize=7.6, color="white", fontweight="bold")
        ax_c.text(102, yi, f"med {med}", va="center", ha="left", fontsize=7.5, color="#222222")

    ax_c.set_yticks(y_c)
    ax_c.set_yticklabels([c[0] for c in cats], fontsize=8.2)
    ax_c.set_xlim(0, 126)
    ax_c.set_xticks([0, 25, 50, 75, 100])
    ax_c.set_xlabel("Representative sequence length composition (%)", fontsize=8.8)
    ax_c.set_title("Length composition and median ORF size", fontsize=10.2, fontweight="bold", pad=10)
    for sp in ["top", "right"]:
        ax_c.spines[sp].set_visible(False)
    ax_c.legend(loc="upper right", bbox_to_anchor=(1.0, 1.02), ncol=2, frameon=False, fontsize=8.0)
    ax_c.text(-0.32, 1.06, "c", transform=ax_c.transAxes, fontsize=13, fontweight="bold", va="top")

    out_pdf = os.path.join(OUT, "fig10_dark_matter.pdf")
    out_png = os.path.join(OUT, "fig10_dark_matter.png")
    fig.savefig(out_pdf, bbox_inches="tight")
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved", out_pdf)


def generate_supp_endemicity_and_mobilome_and_s4():
    """Generate clean vector PDFs for Suppl. Fig. S5 (endemicity), Suppl. Fig. S6 (genus BGC), and Suppl. Fig. S8b (mobilome)."""
    # 1. Regenerate Genus-level BGC distribution directly from Table S9 + Table S10 as a high-res vector PDF
    s9 = pd.read_excel(os.path.join(ROOT, "source", "tiannyu-2026-10-18", "Empty quarter project supplementary table-latest-9.xlsx"), sheet_name="Table S9", header=2)
    s10 = pd.read_excel(os.path.join(ROOT, "source", "tiannyu-2026-10-18", "Empty quarter project supplementary table-latest-9.xlsx"), sheet_name="Table S10", header=2)
    s9 = s9[s9["GenomeID"].notna() & ~s9["GenomeID"].astype(str).str.startswith("Total")].copy()
    s9["norm"] = s9["sequencing ID"].astype(str).str.strip().str.replace("_metaflye", "", regex=False).str.replace("-metaflye", "", regex=False)
    s10["norm"] = s10["sequencing ID"].astype(str).str.strip().str.replace("_metaflye", "", regex=False).str.replace("-metaflye", "", regex=False)
    m9 = s9.merge(s10[["norm", "site", "class", "genus"]], on="norm", how="left")
    m9["genus_clean"] = m9["genus"].fillna("Unclassified").replace("", "Unclassified")
    meta_cols = {"GenomeID", "genome type", "sequencing ID", "Taxon (GTDB-tk)", "Gram type", "Calculation", "Biosynthetic Regions", "Estimated Biosynthetic  product", "norm", "site", "class", "genus", "genus_clean"}
    bgc_cols = [c for c in s9.columns if c not in meta_cols]
    for c in bgc_cols + ["Biosynthetic Regions"]:
        m9[c] = pd.to_numeric(m9[c], errors="coerce").fillna(0)

    top_genera = m9.groupby("genus_clean")["Biosynthetic Regions"].sum().sort_values(ascending=False).head(25).index.tolist()
    sub_g = m9[m9["genus_clean"].isin(top_genera)].groupby("genus_clean")[bgc_cols].mean().loc[top_genera[::-1]]
    g_counts = m9.groupby("genus_clean").size().loc[top_genera[::-1]]
    clean_col_names = [c.replace("\n", " ").replace("Metallophoe", "Metallophore") for c in bgc_cols]

    fig, ax = plt.subplots(figsize=(13.5, 7.6))
    im = ax.imshow(sub_g.values, aspect="auto", cmap="Purples")
    ax.set_yticks(range(len(top_genera)))
    ax.set_yticklabels([f"{g} (n={g_counts[g]})" for g in top_genera[::-1]], fontsize=8.5, fontstyle="italic")
    ax.set_xticks(range(len(bgc_cols)))
    ax.set_xticklabels(clean_col_names, fontsize=8.0, rotation=45, ha="right")
    for i in range(sub_g.shape[0]):
        for j in range(sub_g.shape[1]):
            val = sub_g.values[i, j]
            if val >= 0.1:
                ax.text(j, i, f"{val:.1f}", ha="center", va="center", fontsize=6.5, color="white" if val > 2.2 else "black")
    cbar = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
    cbar.set_label("Mean BGC regions per genome", fontsize=9.0)
    ax.set_title("Genus-level distribution of secondary metabolite BGC categories (top 25 genera by BGC count)", fontsize=10.5, fontweight="bold", pad=10)
    fig.savefig(os.path.join(OUT, "figS6_genus_bgc.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(OUT, "figS6_genus_bgc.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved figS6_genus_bgc.pdf")

    # 2. Regenerate clean GTDB R226 ANI distribution & match category breakdown (figS5_endemicity.pdf)
    end_tsv = os.path.join(ROOT, "analyses-ibex", "07_endemicity", "results", "endemicity_per_genome_gtdb.tsv")
    if not os.path.exists(end_tsv):
        end_tsv = os.path.join(ROOT, "analyses-ibex", "07_endemicity", "results", "endemicity_per_genome.tsv")
    edf = pd.read_csv(end_tsv, sep="\t")
    edf["best_ani_num"] = pd.to_numeric(edf["best_ani"], errors="coerce")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.4), gridspec_kw={"width_ratios": [1.15, 1.0], "wspace": 0.25})
    s59_ani = edf[(edf["site"] == "S59") & (edf["best_ani_num"] > 0)]["best_ani_num"]
    s60_ani = edf[(edf["site"] == "S60") & (edf["best_ani_num"] > 0)]["best_ani_num"]
    bins = np.linspace(80, 100, 21)
    ax1.hist(s59_ani, bins=bins, alpha=0.65, color="#c85a5a", label=f"Site 59 hypersaline (n={len(edf[edf['site']=='S59'])})")
    ax1.hist(s60_ani, bins=bins, alpha=0.65, color="#4b8bbe", label=f"Site 60 oasis (n={len(edf[edf['site']=='S60'])})")
    ax1.axvline(95.0, color="black", ls="--", lw=1.2)
    ax1.text(95.2, 41, "95% ANI\n(species boundary)", fontsize=8.0, va="top")
    ax1.set_xlabel("Best-hit ANI to nearest GTDB R226 representative (%)", fontsize=9.2)
    ax1.set_ylabel("Genome count", fontsize=9.2)
    ax1.set_title("Best-hit ANI distribution against GTDB R226", fontsize=10.2, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=8.2, frameon=True)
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
    p_end = [((g["endemicity"] == "endemic").sum() / len(g) * 100) for _, g in groups]
    ax2.bar(x2, p_cos, width=0.62, color=c_cos, label=r"Cosmopolitan ($\geq 95\%$ ANI)")
    ax2.bar(x2, p_reg, bottom=p_cos, width=0.62, color=c_reg, label="Regional (80-95% ANI)")
    ax2.bar(x2, p_end, bottom=np.array(p_cos) + np.array(p_reg), width=0.62, color=c_end, label="<80% ANI / no close match")
    for xi, c_v, r_v in zip(x2, p_cos, p_reg):
        ax2.text(xi, c_v / 2, f"{c_v:.1f}%", ha="center", va="center", color="white", fontsize=8.0, fontweight="bold")
        ax2.text(xi, c_v + r_v / 2, f"{r_v:.1f}%", ha="center", va="center", color="#222222", fontsize=8.0, fontweight="bold")
    ax2.set_xticks(x2)
    ax2.set_xticklabels([lbl for lbl, _ in groups], fontsize=8.5)
    ax2.set_ylim(0, 100)
    ax2.set_ylabel("Genomes (%)", fontsize=9.2)
    ax2.set_title("GTDB R226 reference match categories", fontsize=10.2, fontweight="bold")
    ax2.legend(loc="lower right", fontsize=7.6, frameon=True, framealpha=0.92)
    for sp in ["top", "right"]:
        ax2.spines[sp].set_visible(False)
    ax2.text(-0.14, 1.06, "b", transform=ax2.transAxes, fontsize=13, fontweight="bold", va="top")

    fig.savefig(os.path.join(OUT, "figS5_endemicity.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(OUT, "figS5_endemicity.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved figS5_endemicity.pdf")


if __name__ == "__main__":
    # The author-drawn panels (Figs. 2-5, 7, 8 and their supplements) are cropped from the
    # slide source when it is present; the data-driven figures below need only the tables
    # in this repository.
    if os.path.exists(os.path.join(ROOT, "source", "tiannyu-2026-10-18", "EQ paper main figures.pptx")):
        process_pptx_and_crop()
    generate_fig6_phylo_and_pangenome()
    generate_fig9_plasmid_and_crossfeeding()
    generate_fig10_dark_matter()
    generate_supp_endemicity_and_mobilome_and_s4()
