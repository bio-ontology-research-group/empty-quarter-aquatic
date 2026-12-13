# Reproducibility package: cultivation-linked genomes from two Rub' al-Khali aquatic systems

This repository holds the data, analysis outputs, scripts and checks behind the manuscript
"Lineage conservation and plasmid-borne RuBisCO and hydrogenase genes in cultivation-linked
genomes from two contrasting Rub' al-Khali aquatic systems" (Wang et al.). The study compares
211 genomes (124 single-colony isolates and 87 enrichment metagenome-assembled genomes) from a
hypersaline pond system (Site 59) and a sulfidic oasis (Site 60).

## Relation to the Rub' al-Khali Pangenome Reference

The Rub' al-Khali Pangenome Reference (RAK-PR; Lopez-Velazquez et al., "Cultured
bacterial genomes, pangenome graphs and a knowledge graph from the Rub' al-Khali"; ENA study
`PRJEB111735`; Zenodo deposit pending publication) is the reference record for the samples,
cultures, sequencing runs, genome identifiers, quality tiers and species clusters used here.
`data/rakpr/` holds the RAK-PR deposit tables this package is checked against, and
`provenance/evidence/rakpr-isolate-crosswalk.tsv` maps every aquatic isolate to its RAK-PR record.

| Aquatic genomes | Reads | Assembly analysed here | RAK-PR record |
|---|---|---|---|
| 113 isolates | RAK-PR PromethION runs in ENA `PRJEB111735` | 110 Flye, 2 metaFlye bins (`MR59-10`, `MR59-67`), 1 hifiasm (`MR59-15`), in `data/genomes/` | 105 in the RAK-PR catalogue, 4 below its quality threshold, 4 as multi-bin records |
| 11 isolates (ten PromethION `rh` assemblies on flow cell `PBC71790` and `09_MR59-20` on `PBC78637`) | this study (ENA submission pending) | Flye assembly, in `data/genomes/` | none |
| 87 enrichment MAGs (nine PromethION `FLO-PRO114M` enrichment metagenomes) | this study (ENA submission pending) | MAG (`Flye --meta` / `metaMDBG`), in `data/genomes/` | none |

RAK-PR deposits hifiasm assemblies of the isolate read sets; this study analysed 121 Flye assemblies,
2 metaFlye bins (`MR59-10`, `MR59-67`), and 1 hifiasm assembly (`MR59-15`) of the isolate read sets,
and all 211 assemblies analysed here are distributed in this repository. `scripts/check_rakpr_concordance.py`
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
- `analyses-ibex/02_salinity/osmo_per_category.tsv` (and `mag_summary.tsv`, `osmo_per_ko.tsv`): osmoadaptation gene copy densities across the paired 70 g/L (HPEM; legacy `HPEM-7`, n = 7 MAGs) and 150 g/L (HPEM-2; legacy `HPEM-15`, n = 5 MAGs) Site 59 enrichments.
- `scripts/reproduce_bvbrc_permanova.py` and `analyses-ibex/10_comment_analyses/bvbrc_permanova.tsv`: direct reproduction of the BV-BRC subsystem binary Jaccard PERMANOVA from Sheet `Table S10`.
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
| Fig. 1 | `scripts/figure1_sites.py` from Table S2 and the original map/photograph panel in `figures/clean/slide-02.png` |
| Fig. 2, Fig. S2, Fig. S4 | `reproduction/D_profiles/scripts/60_figures.py` and `75_figure_s3.py` from regenerated profile tables |
| Fig. 4 | `reproduction/E_bgc/scripts/50_gcf_figure.py` from regenerated antiSMASH/BiG-SCAPE tables |
| Fig. 3c, Fig. 6, Fig. 7, Fig. 9, Fig. S1, Fig. S5, Fig. S6, Fig. S8b, Fig. S9 | `scripts/generate_clean_figures.py` from the tables in this repository |
| Figs. 3a–b, 5, 8, S3, S7, S8a | author-drawn / PowerPoint panels cleaned via `scripts/generate_clean_figures.py`; underlying values are in the supplementary workbook |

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
| `F_structure` | MMseqs2 protein families, Swiss-Prot search, ProstT5/Foldseek search against AFDB50 | archived auxiliary analysis (omitted from revised supplement) |
| `G_candidate_families` | Prokka annotation, DIAMOND search against novel metagenome protein families, MCL clustering, gene-context linkage | archived auxiliary analysis (omitted from revised supplement) |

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

## Tiannyu revision, 13 December 2026

The manuscript retains the existing scientific narrative while correcting the author's medium
recipes and sample names, the singleton denominator, pathway interpretation and replicon plot.
The complete current run gives 768 GCFs, including 519 singletons; 189 of the 249 multi-member
families (75.9%) are site-restricted. The original 836-family run record is not recovered.

To reproduce Figure 2, use `reproduction/D_profiles/scripts/30_es_genus_table.py`, then
`40_genus_inventories.py`, then `60_figures.py`. The NCBI-to-GTDB mapping is
`reproduction/D_profiles/results/ncbi_to_gtdb_genus.tsv`, generated by
`20_ncbi_gtdb_genus_map.py`. The outlier is 59-MR-MD1: (924 − 12)/23 = 39.65.
Raw legacy sample filenames are retained; joins normalize Site 60 sediment to 60-MR-MD1.

The tested Python packages are recorded in `requirements-revision.txt`; the check outcome
and its scope are documented in `revision-20261213/VALIDATION.md`.

`python scripts/revise_tiannyu_outputs.py "$PWD"` updates the workbook and regenerates the
revised figures from archived inputs; `python scripts/check_tiannyu_revision.py "$PWD"`
checks the revision quantities. Run substantive computations through Slurm on IBEX/Shaheen.
After deliberately regenerating outputs, refresh `MANIFEST.tsv` with
`python scripts/verify_manifest.py --write`, then run `bash run_all_checks.sh`.
The F/G checks retain verification of archived auxiliary analyses but no longer require text
from sections removed before this revision. They do not claim those results are in the paper.

The public Zenodo deposit is still pending. Two inherited raster panels retain their original
site colors; regenerated comparisons use Site 59 blue and Site 60 vermillion.
