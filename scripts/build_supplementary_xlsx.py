#!/usr/bin/env python3
"""Build the complete, synchronized Supplementary_Tables_S1_to_S15.xlsx workbook.

Reads:
  - source/tiannyu-2026-10-18/Empty quarter project supplementary table-latest-9.xlsx (Tables S1-S11)
  - provenance/evidence/rakpr-isolate-crosswalk.tsv
  - analyses-ibex/12_phylo_trait/stats_results_complete.tsv
  - analyses-ibex/09_metabolic_complementarity/results/focal_s60_DoL_genera_detailed.tsv
  - reproduction/A_genomes/results/checkm2_quality_report.tsv
  - reproduction/D_profiles/results/table_s5.tsv

Fixes applied deterministically:
  1. Updates 'Supplementary table list' index sheet with all 15 supplementary tables (S1-S15).
  2. Harmonizes the Site 60 sediment sample label from legacy '60-MR-MD2' to '60-MR-MD1' across
     Tables S1-S11 so all tables match the main text and knowledge graph.
  3. Cleans Table S4: removes stray Feb 2024 columns (cols M-Q), fixes the 'averge' typo,
     and computes exact 31-day daily means (0.93/31 = 0.0300, 0.72/31 = 0.0232).
  4. Fixes Table S7 contig counts for MR59-57 (3 -> 2) and MR59-82 (3 -> 4), fixes the
     '16s unmathced' typo, appends ENA/RAK-PR crosswalk columns, and adds CheckM2 v1.1.0 scores.
  5. Forward-fills blank Sample cells across all MAG rows in Table S8 and adds CheckM2 v1.1.0 scores.
  6. Updates Table S5 from reproduction/D_profiles/results/table_s5.tsv.
  7. Populates Table S12 from analyses-ibex/12_phylo_trait/stats_results_complete.tsv
     (R v4.5.0, seed 20261012; 11 finite phylogenetic tests, BH q = 0.144 for t4ss_conj).
  8. Creates Table S13 with the community MRO summary (explicitly labeling the 59-MR-SR1 MAG
     vs WGS stratification and MR60-7 biofilm exclusion without mislabeling 59-MR-SR1-crystal)
     and directed SMETANA cross-feeding network edges (score >= 0.10).
  9. Creates Table S14 with the simulated desert medium (SIM) formulation, Table S6 SIM
     variant codes (SIM-H1..H4-A), and auxiliary isolation-plate/enrichment label crosswalk.
 10. Creates Table S15 with the track-level RAK-PR reconciliation (verified ERZ29440499-ERZ29440517,
     exact 121 Flye / 2 metaFlye / 1 hifiasm breakdown, PromethION FLO-PRO114M provenance)
     and the complete 124-isolate ENA / RAK-PR species-cluster crosswalk.
"""

from __future__ import annotations
import csv
from pathlib import Path
import openpyxl
from openpyxl.styles import Font

ROOT = Path(__file__).resolve().parents[1]
SRC_XLSX = ROOT / "source" / "tiannyu-2026-10-18" / "Empty quarter project supplementary table-latest-9.xlsx"
OUT_XLSX = ROOT / "Supplementary_Tables_S1_to_S15.xlsx"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as fh:
        return [
            {k.strip('"'): v.strip('"') for k, v in row.items()}
            for row in csv.DictReader(fh, delimiter="\t")
        ]


def fix_md1_in_sheet(ws) -> int:
    """Replace legacy '60-MR-MD2' sample ID with '60-MR-MD1' in cells."""
    n = 0
    for row in ws.iter_rows():
        for cell in row:
            if isinstance(cell.value, str) and "60-MR-MD2" in cell.value:
                cell.value = cell.value.replace("60-MR-MD2", "60-MR-MD1")
                n += 1
    return n


def build_workbook(out_path: Path = OUT_XLSX) -> None:
    wb = openpyxl.load_workbook(SRC_XLSX)

    # 1. Update 'Supplementary table list'
    ws_idx = wb["Supplementary table list"]
    for r in range(1, ws_idx.max_row + 15):
        for c in range(1, 7):
            ws_idx.cell(r, c).value = None
    ws_idx.cell(1, 1, "Table of contents: Supplementary Tables S1 to S15").font = Font(bold=True, size=12)
    toc = [
        ("Table S1", "Environmental sample metadata and field parameters for Site 59 and Site 60"),
        ("Table S2", "Physicochemical parameters and dissolved chemical composition of surface-water samples"),
        ("Table S3", "Solid-phase elemental composition of sediment, shoreline soil, and salt-crust samples (WDXRF)"),
        ("Table S4", "NASA POWER daily precipitation records (MERRA-2 and IMERG) over the 31 days preceding sampling (18 Feb - 20 Mar 2023)"),
        ("Table S5", "Alpha-diversity metrics and non-chimeric DADA2 read counts for the eight 16S rRNA amplicon libraries"),
        ("Table S6", "Source, cultivation medium, colony morphology, and Sanger 16S rRNA identification of 239 purified colonies (238 bacterial isolates, 237 assigned to named genera, plus 1 incidental fungal isolate)"),
        ("Table S7", "Assembly quality, Sanger 16S concordance, GTDB R226 classification, and ENA/RAK-PR accessions for the 124 single-colony isolate genomes (plus 18 excluded isolate assemblies)"),
        ("Table S8", "Assembly, binning, CheckM2 quality, and GTDB R226 classification for the 87 low-nutrient aquatic enrichment MAGs (plus 5 excluded low-quality bins)"),
        ("Table S9", "Biosynthetic gene clusters (BGCs) predicted by antiSMASH v8.0.2 across all 211 catalog genomes"),
        ("Table S10", "Genome metadata and BV-BRC subsystem presence-absence matrix (211 genomes x 619 subsystems)"),
        ("Table S11", "Gene-centric comparison of BV-BRC subsystem gene loads across Site 59 (n=131) and Site 60 (n=80)"),
        ("Table S12", "Phylogenetic dispersion (Fritz-Purvis D), ordinary GLM, class-adjusted GLM, and phyloglm results across 12 ecological traits (seeded run; model-derived traits on 210 genomes)"),
        ("Table S13", "Community metabolic resource overlap (MRO) and directed SMETANA cross-feeding network (score >= 0.10) in the Site 60 oasis consortium"),
        ("Table S14", "Composition of simulated desert medium (SIM), SIM variant codes in Table S6, and crosswalk of isolation-plate and enrichment sample labels"),
        ("Table S15", "Track-level and isolate-level reconciliation between the 211-genome aquatic catalog and the 722-genome Rub' al-Khali Pangenome Reference (RAK-PR, PRJEB111735)"),
    ]
    ws_idx.cell(2, 1, "Sheet").font = Font(bold=True)
    ws_idx.cell(2, 2, "Description").font = Font(bold=True)
    for i, (sh, desc) in enumerate(toc, start=3):
        ws_idx.cell(i, 1, sh)
        ws_idx.cell(i, 2, desc)

    # 2. Harmonize '60-MR-MD2' -> '60-MR-MD1' across Tables S1-S11 and fix unit/caption typos
    for sh_name in [f"Table S{i}" for i in range(1, 12)]:
        fix_md1_in_sheet(wb[sh_name])
    for row in wb["Table S2"].iter_rows():
        for cell in row:
            if cell.value == "ms/cm":
                cell.value = "mS/cm"
    for row in wb["Table S3"].iter_rows():
        for cell in row:
            if cell.value == "g/Kg":
                cell.value = "g/kg"
    for row in wb["Table S9"].iter_rows():
        for cell in row:
            if isinstance(cell.value, str) and cell.value.startswith("Table S6 | antiSMASH"):
                cell.value = cell.value.replace("Table S6 | antiSMASH", "Table S9 | antiSMASH", 1)

    # 2b. Clean Table S4 (remove stray Feb 2024 cols M-Q, fix 'averge' typo and 31-day arithmetic)
    ws_s4 = wb["Table S4"]
    for r in range(1, ws_s4.max_row + 5):
        for c in range(6, ws_s4.max_column + 1):
            ws_s4.cell(r, c).value = None
    merra_vals = [float(ws_s4.cell(r, 4).value or 0.0) for r in range(15, 46)]
    imerg_vals = [float(ws_s4.cell(r, 5).value or 0.0) for r in range(15, 46)]
    assert len(merra_vals) == 31 and abs(sum(merra_vals) - 0.93) < 1e-6 and abs(sum(imerg_vals) - 0.72) < 1e-6
    ws_s4.cell(46, 1, "31-day cumulative total").font = Font(bold=True)
    ws_s4.cell(46, 4, round(sum(merra_vals), 2))
    ws_s4.cell(46, 5, round(sum(imerg_vals), 2))
    ws_s4.cell(47, 1, "31-day daily mean").font = Font(bold=True)
    ws_s4.cell(47, 4, round(sum(merra_vals) / 31.0, 4))
    ws_s4.cell(47, 5, round(sum(imerg_vals) / 31.0, 4))

    # 3. Clean Table S7 (fix contig counts for MR59-57 and MR59-82, typo, and append RAK-PR crosswalk)
    ws_s7 = wb["Table S7"]
    contig_fixes = {"MR59-57": 2, "MR59-82": 4}
    fixed_contigs = set()
    for row_idx in range(4, ws_s7.max_row + 1):
        gid = str(ws_s7.cell(row_idx, 2).value or "").strip()
        if gid in contig_fixes:
            ws_s7.cell(row_idx, 15, contig_fixes[gid])
            fixed_contigs.add(gid)
        c1 = ws_s7.cell(row_idx, 1).value
        if isinstance(c1, str) and "unmathced" in c1.lower():
            ws_s7.cell(row_idx, 1, c1.replace("16s unmathced", "16S unmatched").replace("unmathced", "unmatched"))
    assert fixed_contigs == set(contig_fixes), fixed_contigs

    cw_rows = read_tsv(ROOT / "provenance" / "evidence" / "rakpr-isolate-crosswalk.tsv")
    cw_by_id = {r["aquatic_genome_id"]: r for r in cw_rows}
    extra_cols = [
        "rakpr_sample_alias",
        "rakpr_genome_id",
        "rakpr_quality_tier",
        "rakpr_drep171_cluster",
        "is_rakpr_drep171_rep",
        "ena_biosample",
        "ena_experiment",
        "ena_run",
        "ena_assembly",
        "gunc_pass",
        "rakpr_topology",
    ]
    start_col = 49  # column AW (after 'warnings' in col 48)
    for j, cname in enumerate(extra_cols):
        cell = ws_s7.cell(3, start_col + j, cname)
        cell.font = Font(bold=True)
    for row_idx in range(4, 128):
        gid = str(ws_s7.cell(row_idx, 2).value or "").strip()
        if gid in cw_by_id:
            crow = cw_by_id[gid]
            for j, cname in enumerate(extra_cols):
                ws_s7.cell(row_idx, start_col + j, crow.get(cname, ""))

    # 3b. Forward-fill blank Sample cells in Table S8 (both main 87 MAGs and 5 excluded bins)
    ws_s8 = wb["Table S8"]
    for row_range in (range(4, 91), range(99, ws_s8.max_row + 1)):
        last_sample = None
        for row_idx in row_range:
            gid = ws_s8.cell(row_idx, 2).value
            if not gid:
                continue
            val = ws_s8.cell(row_idx, 1).value
            if val is not None and str(val).strip():
                last_sample = str(val).strip()
            elif last_sample is not None:
                ws_s8.cell(row_idx, 1, last_sample)

    # 3c. CheckM2 v1.1.0 catalogue scores (the dRep input) beside the per-assembly values in Tables S7 and S8
    cm2_by_key = {r["Name"]: r for r in read_tsv(ROOT / "reproduction" / "A_genomes" / "results" / "checkm2_quality_report.tsv")}
    cm2 = {r["genome_id"]: cm2_by_key[r["catalog_key"]] for r in read_tsv(ROOT / "data" / "genome_files.tsv")}
    for sheet, key_col, first_row in (("Table S7", 2, 4), ("Table S8", 2, 4)):
        ws = wb[sheet]
        hdr = "CheckM2 v1.1.0 completeness (catalogue scoring)"
        col = next((c for c in range(1, ws.max_column + 1) if ws.cell(3, c).value == hdr), ws.max_column + 1)
        ws.cell(3, col, "CheckM2 v1.1.0 completeness (catalogue scoring)").font = Font(bold=True)
        ws.cell(3, col + 1, "CheckM2 v1.1.0 contamination (catalogue scoring)").font = Font(bold=True)
        for row_idx in range(first_row, ws.max_row + 1):
            key = str(ws.cell(row_idx, key_col).value or "").strip()
            if key in cm2:
                ws.cell(row_idx, col, float(cm2[key]["Completeness"]))
                ws.cell(row_idx, col + 1, float(cm2[key]["Contamination"]))

    # 3d. Table S5: alpha diversity and read counts regenerated in reproduction/D_profiles
    with open(ROOT / "reproduction/D_profiles/results/table_s5.tsv") as fh:
        s5 = {r["sample"]: r for r in csv.DictReader(fh, delimiter="\t")}
    ws_s5 = wb["Table S5"]
    s5_done = 0
    for row in ws_s5.iter_rows(min_row=4):
        r = s5.get(str(row[0].value).strip()) if row[0].value else None
        if r:
            for c, key in zip(row[3:8], ("shannon_ln", "simpson", "chao1", "asv_richness", "nonchimeric_reads")):
                c.value = float(r[key]) if "." in r[key] else int(r[key])
            s5_done += 1
    assert s5_done == 8, s5_done

    # 4. Populate Table S12 (phylogenetic trait tests; one seeded run, model-derived traits on 210 genomes)
    ws_s12 = wb["Table S12"]
    for r in range(1, ws_s12.max_row + 5):
        for c in range(1, 30):
            ws_s12.cell(r, c).value = None
    ws_s12.cell(
        1, 1,
        "Table S12 | Phylogenetic dispersion (Fritz-Purvis D), ordinary GLM, class-adjusted GLM, and phylogenetic logistic regression (phyloglm) across 12 ecological traits (seed 20261012; the five model-derived traits are tested on 210 genomes because isolate MR59-10 has no metabolic model)"
    ).font = Font(bold=True)
    s12_rows = read_tsv(ROOT / "analyses-ibex" / "12_phylo_trait" / "stats_results_complete.tsv")
    s12_headers = list(s12_rows[0].keys())
    for j, h in enumerate(s12_headers, start=1):
        ws_s12.cell(3, j, h).font = Font(bold=True)
    for i, r in enumerate(s12_rows, start=4):
        for j, h in enumerate(s12_headers, start=1):
            ws_s12.cell(i, j, r[h])

    # 5. Create Table S13 (Community MRO + Site 60 SMETANA network)
    if "Table S13" in wb.sheetnames:
        del wb["Table S13"]
    ws_s13 = wb.create_sheet("Table S13")
    ws_s13.cell(1, 1, "Table S13 | Community metabolic resource overlap (MRO) and directed SMETANA cross-feeding interactions (score >= 0.10) in the Site 60 oasis consortium").font = Font(bold=True)
    ws_s13.cell(3, 1, "Part A. Community-level metabolic resource overlap (MRO) across site-by-microhabitat subcommunities").font = Font(bold=True)
    mro_headers = ["Community group", "Available models (n)", "Growth-scored models (n)", "Metabolic resource overlap (MRO)", "Notes"]
    for j, h in enumerate(mro_headers, start=1):
        ws_s13.cell(4, j, h).font = Font(bold=True)
    mro_rows = [
        ("Site 59 shoreline soil, MAGs (59-MR-SR1)", 12, 12, 0.786, "Enrichment MAGs from 59-MR-SR1 (HPEM and HPEM-2); evaluated separately from 59-MR-SR1 WGS isolates"),
        ("Site 59 sediment (59-MR-MD1, 59-MR-MD2)", 61, 60, 0.752, "Pooled WGS isolates and enrichment MAGs"),
        ("Site 59 shoreline soil, WGS (59-MR-SR1)", 30, 26, 0.861, "Modeled WGS isolates from 59-MR-SR1 (excludes MR59-10, which has no model); evaluated separately from 59-MR-SR1 MAGs"),
        ("Site 59 surface water (59-MR-WR1, 59-MR-WR2)", 27, 27, 0.764, "Pooled WGS isolates and enrichment MAGs"),
        ("Site 60 biofilm (60-MR-BF1)", 45, 41, 0.773, "45 of 46 Site 60 biofilm models (excludes MR60-7, misassigned as a Site 60 soil singleton in the original SMETANA grouping)"),
        ("Site 60 sediment (60-MR-MD1)", 25, 25, 0.763, "Pooled WGS isolates and enrichment MAGs"),
        ("Site 60 surface water (60-MR-WR1)", 9, 9, 0.777, "Pooled WGS isolates and enrichment MAGs"),
        ("Site 60 MR60-7 (singleton group)", 1, 0, "Excluded (singleton)", "Biofilm isolate (60-MR-BF1) misassigned to Site 60 soil in the original SMETANA grouping; corrected to biofilm in crosswalk.tsv"),
    ]
    for i, r in enumerate(mro_rows, start=5):
        for j, v in enumerate(r, start=1):
            ws_s13.cell(i, j, v)

    ws_s13.cell(15, 1, "Part B. Directed SMETANA pairwise cross-feeding interactions (smetana >= 0.10) in the Site 60 focal consortium").font = Font(bold=True)
    dol_rows = read_tsv(ROOT / "analyses-ibex" / "09_metabolic_complementarity" / "results" / "focal_s60_DoL_genera_detailed.tsv")
    dol_headers = ["community", "medium", "donor", "receiver", "compound", "scs", "mus", "mps", "smetana"]
    for j, h in enumerate(dol_headers, start=1):
        ws_s13.cell(16, j, h).font = Font(bold=True)
    r_cursor = 17
    for r in dol_rows:
        try:
            if float(r["smetana"]) < 0.10:
                continue
        except ValueError:
            continue
        for j, h in enumerate(dol_headers, start=1):
            ws_s13.cell(r_cursor, j, r[h])
        r_cursor += 1

    # 6. Create Table S14 (SIM medium formulation, SIM variant codes, and auxiliary sample-label crosswalk)
    if "Table S14" in wb.sheetnames:
        del wb["Table S14"]
    ws_s14 = wb.create_sheet("Table S14")
    ws_s14.cell(1, 1, "Table S14 | Composition of simulated desert medium (SIM), SIM variant codes in Table S6, and sample-label crosswalk").font = Font(bold=True)

    ws_s14.cell(3, 1, "Part A. Base composition of simulated desert medium (SIM; per liter of distilled water; add 15 g agar for solid plates; MicrO term MICRO:0000067)").font = Font(bold=True)
    s14a_headers = ["Component", "Amount per liter", "Category"]
    for j, h in enumerate(s14a_headers, start=1):
        ws_s14.cell(4, j, h).font = Font(bold=True)
    s14a_rows = [
        ("Tryptone", "8 g", "Organic nutrient"),
        ("Yeast extract", "1.5 g", "Organic nutrient"),
        ("Glucose", "0.5 g", "Organic nutrient"),
        ("Soluble starch", "0.5 g", "Organic nutrient"),
        ("Sodium pyruvate", "0.3 g", "Organic nutrient"),
        ("Casamino acids", "0.1 g", "Organic nutrient"),
        ("NaCl", "70 g (adjusted 50-150 g/L for Site 59; 0.5-35 g/L for Site 60)", "Major salt"),
        ("Na2SO4", "7 g", "Major salt"),
        ("MgSO4", "3 g", "Major salt"),
        ("K2SO4", "1.3 g", "Major salt"),
        ("CaCl2", "1 g", "Major salt"),
        ("SrSO4", "0.01 g", "Trace mineral salt"),
        ("Na2SiO3", "0.01 g", "Trace mineral salt"),
        ("H3BO3", "0.01 g", "Trace mineral salt"),
        ("NaBr", "0.01 g", "Trace mineral salt"),
        ("NH4Cl", "5.5 mg", "Trace mineral salt"),
        ("NaNO2", "1.5 mg", "Trace mineral salt"),
        ("RbCl", "1.5 mg", "Trace mineral salt"),
        ("Li2SO4", "1.1 mg", "Trace mineral salt"),
        ("Agar (solid plates)", "15 g", "Solidifying agent"),
    ]
    for i, r in enumerate(s14a_rows, start=5):
        for j, v in enumerate(r, start=1):
            ws_s14.cell(i, j, v)

    ws_s14.cell(26, 1, "Part B. SIM isolation-plate medium variant codes recorded in Table S6 (all used on Site 59 hypersaline samples)").font = Font(bold=True)
    s14b_headers = ["Medium code in Table S6", "Site 59 isolates (n)", "Source samples in Table S6", "Description"]
    for j, h in enumerate(s14b_headers, start=1):
        ws_s14.cell(27, j, h).font = Font(bold=True)
    s14b_rows = [
        ("SIM-H1", 13, "59-MR-SR1 (7), 59-MR-WR2 (3), 59-MR-MD2 (2), 59-MR-WR1 (1)", "Halophilic SIM solid-medium formulation H1 (Site 59 salinity series, 50-150 g/L NaCl)"),
        ("SIM-H2", 65, "59-MR-SR1 (17), 59-MR-WR2 (14), 59-MR-MD2 (14), 59-MR-WR1 (10), 59-MR-MD1 (10)", "Halophilic SIM solid-medium formulation H2 (Site 59 salinity series, 50-150 g/L NaCl)"),
        ("SIM-H2-A", 5, "59-MR-WR1 (2), 59-MR-WR2 (2), 59-MR-MD2 (1)", "Amended variant of SIM-H2 solid medium"),
        ("SIM-H3", 4, "59-MR-SR1 (2), 59-MR-WR1 (1), 59-MR-WR2 (1)", "Halophilic SIM solid-medium formulation H3 (Site 59 salinity series, 50-150 g/L NaCl)"),
        ("SIM-H4", 18, "59-MR-MD1 (7), 59-MR-MD2 (4), 59-MR-WR1 (3), 59-MR-SR1 (2), 59-MR-WR2 (2)", "Halophilic SIM solid-medium formulation H4 (Site 59 salinity series, 50-150 g/L NaCl)"),
        ("SIM-H4-A", 3, "59-MR-MD2 (2), 59-MR-MD1 (1)", "Amended variant of SIM-H4 solid medium"),
    ]
    for i, r in enumerate(s14b_rows, start=28):
        for j, v in enumerate(r, start=1):
            ws_s14.cell(i, j, v)

    ws_s14.cell(35, 1, "Part C. Crosswalk of auxiliary isolation-plate, enrichment, and sequencing-manifest sample labels to the eight canonical environmental samples").font = Font(bold=True)
    s14c_headers = ["Auxiliary / manifest label", "Canonical environmental sample", "Site", "Microhabitat", "Where encountered"]
    for j, h in enumerate(s14c_headers, start=1):
        ws_s14.cell(36, j, h).font = Font(bold=True)
    s14c_rows = [
        ("59-WR1", "59-MR-WR1", "Site 59", "Surface water", "Enrichment metagenome and MAG bin names (n = 4 MAGs)"),
        ("59-WR2", "59-MR-WR2", "Site 59", "Surface water", "Enrichment metagenome and MAG bin names (n = 5 MAGs)"),
        ("59-MD1", "59-MR-MD1", "Site 59", "Sediment", "Enrichment metagenome and MAG bin names (n = 14 MAGs)"),
        ("59-MD2", "59-MR-MD2", "Site 59", "Sediment", "Enrichment metagenome and MAG bin names (n = 5 MAGs)"),
        ("59-SR1 (70 / 150)", "59-MR-SR1", "Site 59", "Shoreline soil", "HPEM (70 g/L) and HPEM-2 (150 g/L) enrichment libraries and MAG bin names (n = 12 MAGs)"),
        ("59-MR-SR2", "59-MR-SR1", "Site 59", "Shoreline soil", "Isolation-plate sub-label in crosswalk for isolate MR59-70 (n = 1 WGS)"),
        ("59-MR-SRR1", "59-MR-SR1", "Site 59", "Shoreline soil", "Amplicon FASTQ filename prefix for environmental 16S library"),
        ("60-MR-WR / 60-WR1", "60-MR-WR1", "Site 60", "Surface water", "Crosswalk/RAK-PR isolate alias (n = 5 WGS: MR60-1, MR60-2, MR60-3, MR60-3-2, MR60-4) and MAG bin names (n = 4 MAGs)"),
        ("60-MD1 / 60-MR-MD2 (legacy)", "60-MR-MD1", "Site 60", "Sediment", "Enrichment MAG bin names (n = 20 MAGs) and legacy isolate manifest label (MR60-35); harmonized to 60-MR-MD1"),
        ("60-MR-MD3 / MD4 / MD5", "60-MR-MD1", "Site 60", "Sediment", "Isolation-plate sub-labels in crosswalk for Site 60 sediment isolates MR60-28, MR60-29, and MR60-30"),
        ("60-BF1", "60-MR-BF1", "Site 60", "Biofilm", "Enrichment metagenome and MAG bin names (n = 23 MAGs)"),
    ]
    for i, r in enumerate(s14c_rows, start=37):
        for j, v in enumerate(r, start=1):
            ws_s14.cell(i, j, v)

    # 7. Create Table S15 (RAK-PR reconciliation & 124-isolate ENA crosswalk)
    if "Table S15" in wb.sheetnames:
        del wb["Table S15"]
    ws_s15 = wb.create_sheet("Table S15")
    ws_s15.cell(1, 1, "Table S15 | Reconciliation between the 211-genome aquatic catalog and the 722-genome Rub' al-Khali Pangenome Reference (RAK-PR, ENA study PRJEB111735)").font = Font(bold=True)
    ws_s15.cell(3, 1, "Part A. Track-level reconciliation across PRJEB111735").font = Font(bold=True)
    s15a_headers = ["Cultivation track", "Subset / provenance category", "This study (n)", "RAK-PR catalogue (n)", "Primary assembler", "ENA accession scope (PRJEB111735)"]
    for j, h in enumerate(s15a_headers, start=1):
        ws_s15.cell(4, j, h).font = Font(bold=True)
    s15a_rows = [
        ("Pure-culture isolation (Sites 59 & 60)", "Matched HQ/MQ isolates in RAK-PR (66 SC clusters [65 primary + 1 co-binned]; 46 reps)", 109, 113, "This study: 106 Flye v2.9.5, 2 metaFlye bins (MR59-10, MR59-67), 1 hifiasm (MR59-15); RAK-PR: hifiasm v0.25.0", "ERS29724490-ERS29724620; ERR17154654-ERR17155607; GCA_983227225-GCA_988224615 (INSDC release pending); ERZ29440499-ERZ29440517"),
        ("Pure-culture isolation (Sites 59 & 60)", "Matched ENA isolates passing Flye QC (LQ unbinned in RAK-PR; CheckM2 99.96-100.0% comp, 0.00-0.11% cont)", 4, 0, "Flye v2.9.5 (--nano-hq)", "MR59-30 (ERS29724517/ERR17154687/ERZ29433238), MR59-94 (ERS29724581/ERR17155510/ERZ29433408), MR59-102 (ERS29724494/ERR17154656/ERZ29433147), MR59-103 (ERS29724495/ERR17154657/ERZ29433152)"),
        ("Pure-culture isolation (Sites 59 & 60)", "Additional Sanger-verified PromethION runs (09_MR59-20 on PBC78637; rh02-rh16 on PBC71790)", 11, 0, "Flye v2.9.5 (--nano-hq)", "MR59-20, MR59-110..MR59-113, MR59-116, MR60-31..MR60-33, MR60-35, MR60-36 (ENA read submission pending; assemblies in Zenodo deposit)"),
        ("Pure-culture isolation (Sites 59 & 60)", "GridION pilot (sample11/12/14/31), replicate sub-colony (MR59-63-2), & 12 Sanger-excluded PromethION cultures in RAK-PR", 0, 18, "hifiasm v0.25.0 (--ont)", "ERR17154684-ERR17155724; GCA_983254105-GCA_988224635; ERZ29440499-ERZ29440578 (plus LQ MR59-59: ERS29724546/ERZ29433229)"),
        ("Low-nutrient aquatic enrichment (Sites 59 & 60)", "Habitat-mimicking HPEM, HPEM-2, and OEM consortia (9 PromethION FLO-PRO114M libraries)", 87, 0, "Flye v2.9.5 (--meta) + metaMDBG v1.1", "Site 59 (n=40 MAGs) and Site 60 (n=47 MAGs) (ENA read submission pending; assemblies in Zenodo deposit)"),
        ("Selective M9/LB enrichment (Sites 41 & 60)", "Carbon-, hydrocarbon-, aromatic-, and NaCl-amended enrichments (companion study)", 0, 520, "Flye v2.9.5 (--meta)", "ERS29724651-ERS29724784; ERR17153103-ERR17156130; GCA_983228455-GCA_983751635; ERZ29431745-ERZ29440574"),
        ("Thermophilic isolation (Sites 54, 55, & 56)", "Expedition Trip 5 (50 C) thermophilic pure cultures", 0, 71, "hifiasm v0.25.0 (--ont)", "ERS29724805-ERS29724876; ERR17155628-ERR17155962; GCA_983235965-GCA_988224665; ERZ29440170-ERZ29440576"),
        ("Total catalogued genomes", "All tracks combined", 211, 722, "--", "122 aquatic SGCs (this study); 171 RAK-PR SC clusters"),
    ]
    for i, r in enumerate(s15a_rows, start=5):
        for j, v in enumerate(r, start=1):
            ws_s15.cell(i, j, v)

    ws_s15.cell(15, 1, "Part B. Complete 124-isolate ENA and RAK-PR crosswalk (provenance/evidence/rakpr-isolate-crosswalk.tsv)").font = Font(bold=True)
    cw_headers = list(cw_rows[0].keys())
    for j, h in enumerate(cw_headers, start=1):
        ws_s15.cell(16, j, h).font = Font(bold=True)
    for i, r in enumerate(cw_rows, start=17):
        for j, h in enumerate(cw_headers, start=1):
            ws_s15.cell(i, j, r[h])

    wb.save(out_path)
    print(f"Saved synchronized workbook to {out_path}")


if __name__ == "__main__":
    build_workbook()
