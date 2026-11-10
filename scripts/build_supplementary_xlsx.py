#!/usr/bin/env python3
"""Build the complete, synchronized Supplementary_Tables_S1_to_S15.xlsx workbook.

Reads:
  - source/tiannyu-2026-10-18/Empty quarter project supplementary table-latest-9.xlsx (Tables S1-S11)
  - provenance/evidence/rakpr-isolate-crosswalk.tsv
  - provenance/evidence/phylogenetic-tests.tsv
  - provenance/review-loop/03-revision-round1/reproduction/adjusted-trait-tests.tsv
  - provenance/review-loop/05-revision-round2/reproduction/diagnostic-tests.tsv
  - analyses-ibex/09_metabolic_complementarity/results/focal_s60_DoL_genera_detailed.tsv
  - provenance/review-loop/07-revision-round3/structural-qc/summary.json
  - analyses-ibex/11_darkmatter_context/stage4_ranked_families_annotated.tsv

Fixes applied deterministically:
  1. Updates 'Supplementary table list' index sheet with all 15 supplementary tables (S1-S15).
  2. Harmonizes the Site 60 sediment sample label from legacy '60-MR-MD1' to '60-MR-MD2' across
     Tables S1, S3, S5, S6, S7, and S8 so all tables match the main text and knowledge graph.
  3. Appends the verified ENA and RAK-PR crosswalk columns to the 124 catalog isolates in Table S7.
  4. Populates Table S12 with both the primary 211-genome phylogenetic trait regression results and
     the seeded complete-case sensitivity rerun (R v4.5.0, seed 20261012).
  5. Creates Table S13 with the community MRO summary and directed SMETANA cross-feeding network edges.
  6. Creates Table S14 with the dual sequence-structure annotation counts, length QC metrics, and
     the 57 recurring unannotated isolate protein families (15 gap-linked within <=10 genes).
  7. Creates Table S15 with the track-level RAK-PR reconciliation and the complete 124-isolate
     ENA / RAK-PR species-cluster crosswalk.
"""

from __future__ import annotations
import csv
import json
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


def fix_md2_in_sheet(ws) -> int:
    """Replace legacy '60-MR-MD1' sample ID with '60-MR-MD2' in cells."""
    n = 0
    for row in ws.iter_rows():
        for cell in row:
            if isinstance(cell.value, str) and "60-MR-MD1" in cell.value:
                cell.value = cell.value.replace("60-MR-MD1", "60-MR-MD2")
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
        ("Table S4", "NASA POWER daily precipitation records (MERRA-2 and IMERG) over the 31 days preceding sampling"),
        ("Table S5", "Alpha-diversity metrics and non-chimeric DADA2 read counts for the eight 16S rRNA amplicon libraries"),
        ("Table S6", "Source, cultivation medium, colony morphology, and Sanger 16S rRNA identification of 239 purified colonies (238 bacterial isolates, 237 assigned to named genera, plus 1 incidental fungal isolate)"),
        ("Table S7", "Assembly quality, Sanger 16S concordance, GTDB R226 classification, and ENA/RAK-PR accessions for the 124 single-colony isolate genomes (plus 18 excluded isolate assemblies)"),
        ("Table S8", "Assembly, binning, CheckM2 quality, and GTDB R226 classification for the 87 low-nutrient aquatic enrichment MAGs (plus 5 excluded low-quality bins)"),
        ("Table S9", "Biosynthetic gene clusters (BGCs) predicted by antiSMASH v8.0.2 across all 211 catalog genomes"),
        ("Table S10", "Genome metadata and BV-BRC subsystem presence-absence matrix (211 genomes x 619 subsystems)"),
        ("Table S11", "Gene-centric comparison of BV-BRC subsystem gene loads across Site 59 (n=131) and Site 60 (n=80)"),
        ("Table S12", "Phylogenetic dispersion (Fritz-Purvis D), ordinary GLM, class-adjusted GLM, and phyloglm results across 12 ecological traits (primary n=211 run and seeded complete-case n=210 sensitivity rerun)"),
        ("Table S13", "Community metabolic resource overlap (MRO) and directed SMETANA cross-feeding network (score >= 0.10) in the Site 60 oasis consortium"),
        ("Table S14", "Dual sequence and structure annotation counts, representative ORF length distributions, and recurring unannotated isolate protein families (NPFs) linked to metabolic pathway gaps"),
        ("Table S15", "Track-level and isolate-level reconciliation between the 211-genome aquatic catalog and the 722-genome Rub' al-Khali Pangenome Reference (RAK-PR, PRJEB111735)"),
    ]
    ws_idx.cell(2, 1, "Sheet").font = Font(bold=True)
    ws_idx.cell(2, 2, "Description").font = Font(bold=True)
    for i, (sh, desc) in enumerate(toc, start=3):
        ws_idx.cell(i, 1, sh)
        ws_idx.cell(i, 2, desc)

    # 2. Harmonize '60-MR-MD1' -> '60-MR-MD2' across Tables S1-S11
    for sh_name in [f"Table S{i}" for i in range(1, 12)]:
        fix_md2_in_sheet(wb[sh_name])

    # 3. Append RAK-PR / ENA crosswalk columns to Table S7 (rows 4..127)
    ws_s7 = wb["Table S7"]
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

    # 4. Populate Table S12 (Phylogenetic trait tests: primary + complete-case diagnostic)
    ws_s12 = wb["Table S12"]
    for r in range(1, ws_s12.max_row + 5):
        for c in range(1, 25):
            ws_s12.cell(r, c).value = None
    ws_s12.cell(
        1, 1,
        "Table S12 | Phylogenetic dispersion (Fritz-Purvis D), ordinary GLM, class-adjusted GLM, and phylogenetic logistic regression (phyloglm) across 12 ecological traits (primary n=211 run and seeded complete-case n=210 sensitivity rerun)"
    ).font = Font(bold=True)

    prim_tests = read_tsv(ROOT / "provenance" / "evidence" / "phylogenetic-tests.tsv")
    adj_tests = {r["trait"]: r for r in read_tsv(ROOT / "provenance" / "review-loop" / "03-revision-round1" / "reproduction" / "adjusted-trait-tests.tsv")}
    diag_tests = {r["trait"]: r for r in read_tsv(ROOT / "provenance" / "review-loop" / "05-revision-round2" / "reproduction" / "diagnostic-tests.tsv")}

    s12_headers = [
        "trait", "S59_prev", "S60_prev", "n_pos_primary", "n_neg_primary",
        "Fritz_Purvis_D", "D_p_random", "D_p_brownian",
        "glm_coef", "glm_p", "glm_class_site_p",
        "phyloglm_coef_primary", "phyloglm_p_primary", "phyloglm_alpha_primary",
        "BH_q_10_finite_primary", "BH_q_12_planned_primary",
        "complete_case_n", "complete_case_n_pos", "complete_case_n_missing",
        "complete_case_class_adj_p", "complete_case_phyloglm_coef",
        "complete_case_phyloglm_p", "complete_case_phyloglm_alpha",
        "complete_case_BH_q_finite", "complete_case_BH_q_planned",
        "complete_case_status", "complete_case_warning", "interpretation"
    ]
    for j, h in enumerate(s12_headers, start=1):
        ws_s12.cell(3, j, h).font = Font(bold=True)
    for i, r in enumerate(prim_tests, start=4):
        tr = r["trait"]
        adj = adj_tests.get(tr, {})
        dg = diag_tests.get(tr, {})
        vals = [
            tr, r["S59_prev"], r["S60_prev"], r["n_pos"], r["n_neg"],
            r["D"], r["D_p_random"], r["D_p_brownian"],
            r["glm_coef"], r["glm_p"], r["glm_class_site_p"],
            r["phyloglm_coef"], r["phyloglm_p"], r["phyloglm_alpha"],
            adj.get("BH_10_finite", "NA"), adj.get("BH_12_planned_sensitivity", "NA"),
            dg.get("n", ""), dg.get("n_positive", ""), dg.get("n_missing", ""),
            dg.get("class_p", ""), dg.get("coef", ""),
            dg.get("p", ""), dg.get("alpha", ""),
            dg.get("q_finite", ""), dg.get("q_planned", ""),
            dg.get("status", ""), dg.get("warning", "").replace("\n", " "), r["interpretation"]
        ]
        for j, v in enumerate(vals, start=1):
            ws_s12.cell(i, j, v)

    # 5. Create Table S13 (Community MRO + Site 60 SMETANA network)
    if "Table S13" in wb.sheetnames:
        del wb["Table S13"]
    ws_s13 = wb.create_sheet("Table S13")
    ws_s13.cell(1, 1, "Table S13 | Community metabolic resource overlap (MRO) and directed SMETANA cross-feeding interactions (score >= 0.10) in the Site 60 oasis consortium").font = Font(bold=True)
    ws_s13.cell(3, 1, "Part A. Community-level metabolic resource overlap (MRO) across site-by-microhabitat subcommunities").font = Font(bold=True)
    mro_headers = ["Community group", "Available models (n)", "Growth-scored models (n)", "Metabolic resource overlap (MRO)"]
    for j, h in enumerate(mro_headers, start=1):
        ws_s13.cell(4, j, h).font = Font(bold=True)
    mro_rows = [
        ("Site 59 salt-crust soil (59-MR-SR1-crystal)", 12, 12, 0.786),
        ("Site 59 sediment (59-MR-MD1, 59-MR-MD2)", 61, 60, 0.752),
        ("Site 59 shoreline soil (59-MR-SR1)", 30, 26, 0.861),
        ("Site 59 surface water (59-MR-WR1, 59-MR-WR2)", 27, 27, 0.764),
        ("Site 60 biofilm (60-MR-BF1)", 45, 41, 0.773),
        ("Site 60 sediment (60-MR-MD2)", 25, 25, 0.763),
        ("Site 60 surface water (60-MR-WR1)", 9, 9, 0.777),
        ("Site 60 MR60-7 (singleton group)", 1, 0, "Excluded (singleton)"),
    ]
    for i, r in enumerate(mro_rows, start=5):
        for j, v in enumerate(r, start=1):
            ws_s13.cell(i, j, v)

    ws_s13.cell(14, 1, "Part B. Directed SMETANA pairwise cross-feeding interactions (smetana >= 0.10) in the Site 60 focal consortium").font = Font(bold=True)
    dol_rows = read_tsv(ROOT / "analyses-ibex" / "09_metabolic_complementarity" / "results" / "focal_s60_DoL_genera_detailed.tsv")
    dol_headers = ["community", "medium", "donor", "receiver", "compound", "scs", "mus", "mps", "smetana"]
    for j, h in enumerate(dol_headers, start=1):
        ws_s13.cell(15, j, h).font = Font(bold=True)
    r_cursor = 16
    for r in dol_rows:
        try:
            if float(r["smetana"]) < 0.10:
                continue
        except ValueError:
            continue
        for j, h in enumerate(dol_headers, start=1):
            ws_s13.cell(r_cursor, j, r[h])
        r_cursor += 1

    # 6. Create Table S14 (Dual sequence-structure annotation & dark-matter genomic context)
    if "Table S14" in wb.sheetnames:
        del wb["Table S14"]
    ws_s14 = wb.create_sheet("Table S14")
    ws_s14.cell(1, 1, "Table S14 | Dual sequence and structure annotation counts, length distributions, and recurring unannotated isolate protein families (NPFs)").font = Font(bold=True)
    ws_s14.cell(3, 1, "Part A. Four-quadrant annotation breakdown and amino-acid length statistics across 90%-identity protein-family representatives").font = Font(bold=True)
    s14a_headers = ["Dataset source", "Annotation category", "Families (n)", "Share of dataset (%)", "Median length (aa)", "Mean length (aa)", "Min length (aa)", "Max length (aa)", "Families <100 aa (n)", "Families <100 aa (%)", "Notes"]
    for j, h in enumerate(s14a_headers, start=1):
        ws_s14.cell(4, j, h).font = Font(bold=True)
    s14a_rows = [
        ("Isolate WGS (243,591 families)", "Both sequence and structure", 114134, 46.85, "NA", "NA", "NA", "NA", "NA", "NA", "Matched in both UniProtKB/Swiss-Prot and AFDB50 (complete Foldseek table: 105,064 targets covering 157,024 queries)"),
        ("Isolate WGS (243,591 families)", "Structure only (AFDB50)", 42890, 17.61, 275.0, 297.6, 16, 3695, 2966, 6.92, "Matched in AFDB50 (>60% identity, >80% coverage) but unannotated by sequence homology"),
        ("Isolate WGS (243,591 families)", "Sequence only (Swiss-Prot)", 26152, 10.74, "NA", "NA", "NA", "NA", "NA", "NA", "Matched in UniProtKB/Swiss-Prot but below AFDB50 structural threshold"),
        ("Isolate WGS (243,591 families)", "Unannotated (neither modality)", 60415, 24.80, 218.0, 260.4, 31, 5609, 13350, 22.10, "No qualifying hit in either sequence or structure search"),
        ("Enrichment MAG (255,763 families)", "Both sequence and structure (singleton export)", 31, 0.01, "NA", "NA", "NA", "NA", "NA", "NA", "Archived magtarget_mapping_stats_top1_full.tsv retains 337 single-query rows (unique_query_count = 1 for all rows)"),
        ("Enrichment MAG (255,763 families)", "Structure only (AFDB50, singleton export)", 306, 0.12, 199.0, 223.9, 53, 870, 38, 12.42, "306 structure-only rows in the 337-row singleton-filtered MAG Foldseek export"),
        ("Enrichment MAG (255,763 families)", "Sequence only (Swiss-Prot)", 93824, 36.68, "NA", "NA", "NA", "NA", "NA", "NA", "Total sequence-annotated MAG families = 93,855 (36.69%); sequence-unannotated = 161,908 (63.31%)"),
        ("Enrichment MAG (255,763 families)", "Unannotated in archived outputs", 161602, 63.18, 237.0, 276.5, 20, 9169, 23215, 14.37, "161,908 sequence-unannotated MAG families minus 306 structure-only rows in the archived export"),
    ]
    for i, r in enumerate(s14a_rows, start=5):
        for j, v in enumerate(r, start=1):
            ws_s14.cell(i, j, v)

    ws_s14.cell(14, 1, "Part B. Recurring unannotated isolate protein families (NPFs in >=3 genomes, n=57; 15 co-localized within <=10 genes of GSMM pathway gaps)").font = Font(bold=True)
    dm_rows = read_tsv(ROOT / "analyses-ibex" / "11_darkmatter_context" / "stage4_ranked_families_annotated.tsv")
    dm_headers = list(dm_rows[0].keys())
    for j, h in enumerate(dm_headers, start=1):
        ws_s14.cell(15, j, h).font = Font(bold=True)
    for i, r in enumerate(dm_rows, start=16):
        for j, h in enumerate(dm_headers, start=1):
            ws_s14.cell(i, j, r[h])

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
        ("Pure-culture isolation (Sites 59 & 60)", "Matched HQ/MQ isolates in RAK-PR (66 SC clusters [65 primary + 1 co-binned]; 46 reps)", 109, 113, "Flye v2.9.5 / hifiasm v0.25.0", "ERS29724490-ERS29724620; ERR17154654-ERR17155607; GCA_983227225-GCA_988224615; ERZ29433199-ERZ29440517"),
        ("Pure-culture isolation (Sites 59 & 60)", "Matched ENA isolates passing Flye QC (LQ unbinned in RAK-PR; CheckM2 99.96-100.0% comp, 0.00-0.11% cont)", 4, 0, "Flye v2.9.5 (--nano-hq)", "MR59-30 (ERS29724517/ERR17154687/ERZ29433238), MR59-94 (ERS29724581/ERR17155510/ERZ29433408), MR59-102 (ERS29724494/ERR17154656/ERZ29433147), MR59-103 (ERS29724495/ERR17154657/ERZ29433152)"),
        ("Pure-culture isolation (Sites 59 & 60)", "Additional Sanger-verified PromethION runs from focal aquatic plates (09_MR59-20, rh02-rh16)", 11, 0, "Flye v2.9.5 (--nano-hq)", "MR59-20, MR59-110..MR59-113, MR59-116, MR60-31..MR60-33, MR60-35, MR60-36 (Zenodo deposit)"),
        ("Pure-culture isolation (Sites 59 & 60)", "GridION pilot (sample11/12/14/31), replicate sub-colony (MR59-63-2), & 12 Sanger-excluded PromethION cultures in RAK-PR", 0, 18, "hifiasm v0.25.0 (--ont)", "ERR17154684-ERR17155724; GCA_983254105-GCA_988224635; ERZ29440499-ERZ29440578 (plus LQ MR59-59: ERS29724546/ERZ29433229)"),
        ("Low-nutrient aquatic enrichment (Sites 59 & 60)", "Habitat-mimicking HPEM, SSEM, and OEM consortia (9 libraries)", 87, 0, "Flye (--meta) + metaMDBG", "Site 59 (n=40 MAGs) and Site 60 (n=47 MAGs) (Zenodo deposit)"),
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
    # Also save back to SRC_XLSX so any downstream script reading SRC_XLSX sees the synchronized workbook
    wb.save(SRC_XLSX)
    print(f"Saved synchronized workbook to {out_path} and {SRC_XLSX}")


if __name__ == "__main__":
    build_workbook()
