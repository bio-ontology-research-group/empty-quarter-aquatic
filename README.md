# Reproducibility package: cultivation-linked genomes from two Rub' al-Khali aquatic systems

This repository holds the data, analysis outputs, scripts and checks behind the manuscript
"Lineage conservation and plasmid-borne RuBisCO and hydrogenase genes in cultivation-linked
genomes from two contrasting Rub' al-Khali aquatic systems" (Wang et al.). The study compares
211 genomes (124 single-colony isolates and 87 enrichment metagenome-assembled genomes) from a
hypersaline pond system (Site 59) and a sulfidic oasis (Site 60).

## Relation to the Rub' al-Khali Pangenome Reference

The Rub' al-Khali Pangenome Reference (RAK-PR; Lopez Velazquez and Hoehndorf, "Cultured
bacterial genomes, pangenome graphs and a knowledge graph from the Rub' al-Khali"; ENA study
`PRJEB111735`; Zenodo `10.5281/zenodo.23880198`) is the reference record for the samples,
cultures, sequencing runs, genome identifiers, quality tiers and species clusters used here.
`data/rakpr/` holds the RAK-PR deposit tables this package is checked against, and
`provenance/evidence/rakpr-isolate-crosswalk.tsv` maps every aquatic isolate to its RAK-PR record.

| Aquatic genomes | Reads | Assembly analysed here | RAK-PR record |
|---|---|---|---|
| 113 isolates | RAK-PR runs in ENA `PRJEB111735` | Flye assembly, in `data/genomes/` | 105 in the RAK-PR catalogue, 4 below its quality threshold, 4 as multi-bin records |
| 11 isolates (ten GridION `rh` assemblies and MR59-20) | this study | Flye assembly, in `data/genomes/` | none |
| 87 enrichment MAGs (nine GridION enrichment metagenomes) | this study | MAG, in `data/genomes/` | none |

RAK-PR deposits hifiasm assemblies of the isolate read sets; this study analysed Flye assemblies
of the same read sets. The two are therefore different assemblies of the same cultures, and all
211 assemblies analysed here are distributed in this repository. `scripts/check_rakpr_concordance.py`
compares the two for the 105 isolates present in both catalogues:

- genus assignment agrees for 105 of 105 isolates and species assignment for 104 of 105;
- the 62 aquatic species clusters correspond to 63 RAK-PR clusters, with one aquatic cluster divided in two;
- ectoine synthase, the Kdp potassium pump and dissimilatory sulfite reductase calls agree for every isolate
  with the eggNOG annotation of the RAK-PR assembly; denitrification (98%), conjugative type IV secretion (94%)
  and taurine dioxygenase (87%) agree for most, and every disagreement but two is a marker that the eggNOG
  orthology transfer assigns and the thresholded KOfam search used here does not; the same holds for the
  translesion-polymerase marker (54%);
- the 234-kb RuBisCO and hydrogenase replicon of MR60-2 and MR60-28 is contained without mismatch in a
  single contig of each RAK-PR assembly (`analyses-ibex/14_rakpr_concordance/replicon/`).

Per-isolate values are written to `provenance/rakpr-concordance.tsv`.

## Contents

- `data/genome_files.tsv`: one row per genome with catalogue key, site, read source, RAK-PR identifier,
  and the paths and SHA-256 checksums of its files.
- `data/genomes/`, `data/proteins/`, `data/models/`: the 211 assemblies, 211 protein sets and 210 genome-scale
  metabolic models that were analysed (gzip). MR59-10 has no model.
- `data/rakpr/`: RAK-PR deposit tables (`genomes.tsv`, `species_clusters.tsv`, `sequencing_runs.tsv`,
  `cultures.tsv`), the contig-level comparison of both assemblies of each isolate and the marker genes
  found in the RAK-PR annotations.
- `provenance/evidence/`: genome metadata, CheckM2 quality, dRep clusters, GTDB reference hits and the
  phylogenetic test table.
- `analyses-ibex/`: scripts and outputs of the analyses run on the KAUST IBEX cluster (dereplication,
  osmotic-homeostasis markers, replicon classification, within-genus pangenomes, endemicity, metabolic
  cross-feeding, marker HMM searches, structural annotation, phylogenetic trait regression, mobile-element
  contrast and RAK-PR concordance).
  Scripts take their site-specific locations from environment variables (`IBEX_PROJECT`, `IBEX_SCRATCH`,
  `EQ_WORK_DIR`, `EQ_METAGENOMICS_SCRATCH`, `EQ_METAGENOMICS_PROJECT`, `EQ_RAKPR_DIR`, `CONDA_ROOT`,
  `GTDBTK_REFERENCE`, `CCTYPER_DB`); see `analyses-ibex/env.example.sh`. The same placeholders (for example
  `${IBEX_SCRATCH}/EmptyQuarter_Data/...`) replace the cluster prefixes in the path columns of the provenance
  tables and in the job records; `.domtbl` files and `*.paf` outputs are verbatim tool outputs and keep the
  paths printed by the tools. Slurm logs are written to `logs/` of the submission directory and the account
  is taken from `SBATCH_ACCOUNT`.
- `provenance/review-loop/`: the seeded phylogenetic regression (`fit_traits.R`, trait table, tree and
  results behind Table 4) and the structural-annotation quality control.
- `Supplementary_Tables_S1_to_S15.xlsx`: the supplementary workbook.
- `figures/clean/`: the figure files used in the manuscript.
- `main.tex`, `supplement.tex`, `sections/`, `references.bib`: the manuscript text that the audit reads.
- `scripts/`: verification and figure scripts.
- `MANIFEST.tsv`: size and SHA-256 of every file.

## Figures

| Figure | Source |
|---|---|
| Fig. 1 | `scripts/plot_environment_summary.py` from the Table 1 values |
| Fig. 6, Fig. 9, Fig. S5, Fig. S6, Fig. S10 | `scripts/generate_clean_figures.py` from the tables in this repository |
| Fig. S8b | `analyses-ibex/figures/FigB_mobilome_contrast.pdf` from `analyses-ibex/13_mobilome_contrast/` |
| Figs. 2 to 5, 7, 8, S1 to S4, S7, S8a, S9 | author-drawn panels supplied as images; the underlying values are in the supplementary workbook |

## Re-executed analyses

`reproduction/` holds a re-execution of the analyses from the genomes in this package, run on
2026-11-11. Each part has a `REPORT.md`, a `comparison.tsv` with one row per manuscript quantity
(manuscript value, archived value, re-run value, status), an `expected_differences.tsv` that gives the
cause of every difference, the scripts, the tool versions and the result tables.

| Part | Analyses | Quantities | Reproduced (exact or within tolerance) |
|---|---|---|---|
| `A_genomes` | gene prediction, KOfam, CheckM2, GTDB-Tk, dRep, assembly statistics | 259 | 191 of the 212 compared |
| `B_comparative` | phylogeny, trait regression, endemicity, replicons, mobile elements, defence systems | 396 | 313 of the 358 compared |
| `C_models` | metabolic models, flux tests, SMETANA, structural annotation | 102 | 62 of the 99 compared on the shipped models |

The `manuscript_value` column records the text as it stood before the re-execution; the manuscript in
this package reports the values supported by the re-runs.

Three analyses whose input tables had not been archived were run again from the reads and genomes on
2026-11-12/13 on KAUST Shaheen III. The manuscript reports the values of these runs, and each part has
a `REPORT.md`, its scripts, its result tables and a `check_reproduction.py` that compares the manuscript
text with the tables.

| Part | Analyses | Manuscript items |
|---|---|---|
| `D_profiles` | Kraken 2/Bracken profiles of the enrichment metagenomes, nf-core/ampliseq on the 16S amplicons, genus inventories, PERMANOVA, amplicon diversity | Table 2, Table S5, Fig. 2, Fig. S3, Fig. S4 |
| `E_bgc` | antiSMASH regions, BiG-SCAPE gene cluster families | Fig. 4 and the GCF counts |
| `F_structure` | MMseqs2 protein families, Swiss-Prot search, ProstT5/Foldseek search against AFDB50 | Text S2, Table S14, Fig. S10 |
| `G_candidate_families` | Prokka annotation, DIAMOND search against novel metagenome protein families, MCL clustering, gene-context linkage | Text S2, Table S14 part B |

BV-BRC annotations and CheckM v1 were not re-run. The metagenome and amplicon reads are not part of the
package; the scripts read them from the locations set in `reproduction/env.example.sh`.

## Running the checks

```bash
bash run_all_checks.sh                         # Python >= 3.10 with openpyxl
python3 scripts/generate_clean_figures.py      # additionally numpy, pandas, matplotlib
```

The checks verify every file checksum, confirm that the genomes, proteins and models are the analysed
files, compare the catalogue with RAK-PR, recount the numbers stated in the manuscript from the evidence
tables, and verify the regression, pangenome, cross-feeding, structural and replicon outputs. Assembly,
annotation, phylogenetic inference and metabolic reconstruction ran on IBEX; their scripts are in
`analyses-ibex/` and their outputs are verified here by checksum.

## Licence

Data are released under CC BY 4.0 and code under the MIT licence (`LICENSE`).
