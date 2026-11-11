# Part C re-execution: metabolic models, flux tests, community models, structural annotation

Re-run on 2026-11-11 on KAUST IBEX (Slurm). `comparison.tsv` has one row per manuscript quantity (102
rows) with the manuscript value, the archived output value and three re-run values: the shipped models
re-analysed, models rebuilt against the current gapseq sequence database, and models rebuilt against
the sequence database of the bioconda gapseq 1.4.0 package. `check_reproduction.py` rebuilds the table
from `results/` and exits 0 only when every difference is listed, with its cause, in
`expected_differences.tsv` (67 entries). Versions are in `versions.tsv`.

## Status

| Model set | Reproduced | Differs | Not re-run or not applicable |
|---|---|---|---|
| Shipped models and archive checks | 62 | 37 | 3 |
| Rebuilt, current sequence database | 33 | 19 | 50 |
| Rebuilt, gapseq 1.4.0 package sequence database | 37 | 11 | 54 |

Of the 37 differences on the shipped models, 26 are structural-annotation rows.

## Model reconstruction

All 211 genomes were rebuilt twice with the original binary (gapsmith 0.1.0), data directory and
command. The models shipped with the package were built on 2026-06-16.

- **The sequence database changed after the original run.** `data_merged/seq` points to the sequence
  database of a gapseq conda environment, which was overwritten around 2026-06-24. The current database
  has 46,886 additional files and 8,000 files with different content relative to the gapseq 1.4.0
  package (`results/models/seqdb_current_vs_package.tsv`). The June state is not archived.
- **Rebuild on the package database** recovers the shipped models closely: 9 of 210 byte-identical,
  a median of 2 reactions present only in the shipped model and 4 shared reactions with changed rules or
  bounds. The rebuild on the current database gives 0 identical models and medians of 14 and 82.
- **Run-to-run variation is small.** `gapsmith-find` writes its concatenated reference FASTA in hash-map
  order, so weak DIAMOND hits vary (4 to 35 lines of `all-Reactions.tbl`). The gap-filled model was
  identical across repeats for 4 of 5 test genomes (`results/models/determinism.tsv`).
- **MR59-10** had no model because the manifest matched it to the protein file of MR59-100. With its own
  proteins it builds and grows (0.083) on both databases.

## What reproduced on all three model sets

- Calvin-Benson-Bassham flux in 0 of 130 Site 59 and 6 of 80 Site 60 models, the same six genomes;
  80 carboxylase homology hits.
- Nitrogenase flux in 0 of 130 and 3 of 80 models, the same three genomes; 134 homology hits.
- Oxidative sulfur flux in 15 of 130 and 19 of 80 models; Sox hits 46.2% and 41.2%; 7 of 11 PF02788
  genomes with Sox reactions; sulfoquinovose and DMSP gene content with zero flux.
- Dark-matter linkage: 57, 15 and 11 families.
- The focal Site 60 community (7 *Allorhizobium*, 2 *Hydrogenophaga*, 1 *Rubrivivax*) and the L-proline,
  ferrous iron, heme and L-cysteine donations stated in the manuscript.

## What depends on the reconstruction

| Quantity | Manuscript and shipped | Rebuilt, current database | Rebuilt, package database |
|---|---|---|---|
| Organosulfur catabolism | 108/130, 67/80 | 114/130, 70/80 | 108/130, 68/80 |
| Cysteate degradation | 38/130, 6/80 | 27/130, 4/80 | 38/130, 6/80 |
| Cysteate, Gammaproteobacteria | 32%, 6% | 17%, 0% | 32%, 6% |
| [NiFe]-hydrogenase prevalence | 0.153, 0.362 | 0.160, 0.362 | 0.153, 0.338 |

Every qualitative statement on these quantities holds on all three sets.

## Hydrogenase and nitrogenase

Flux variability analysis (nitrogenase at 50% or more of its loopless flux, biomass at 10% or more):
all three nitrogenase-flux models can carry coupled hydrogenase flux on every model set, and it is
obligatory under both objectives only in *Hydrogenophaga* EQ60_MAG27 (`results/*/hydfva.tsv`). The
manuscript states this result.

## Community models (SMETANA 1.2.1)

- Resource overlap on the shipped models: 5 of 7 communities reproduce the archived value exactly.
  Site 60 sediment gives 0.761 (archive 0.763) and Site 60 surface water 0.763 (archive 0.777). The
  range 0.752 to 0.861 reproduces. Table S13 reports the archived values.
- The detailed exchange step varies between runs on identical models. Three replicates agree with each
  other and share 90 of 98 exchanges with the archive; the first re-run shares 69
  (`results/smetana_determinism/edge_comparison.txt`). Hash seed and CPU type were ruled out; the cause
  is open.

## Structural annotation

A sample of 1,256 representatives was re-annotated with ProstT5 (Foldseek 10.941cd33) and searched
against AFDB50 v6 (identity above 0.60, query coverage above 0.80). 165 of 250 isolate structure-only
representatives, 186 of 250 with both annotations and 250 of 306 MAG structure-only representatives
again have a passing hit; 187 of 250 isolate and 127 of 200 MAG unannotated representatives again have
none. The original search parameters are not archived. Further differences: protein lengths in Tables
S6 and S14 include the stop symbol; the Table S14 summary statistics differ from the archive; the
structural run used a different genome set; re-clustering gives 247,297 and 255,710 representatives
(manuscript 243,591 and 255,763).

## Not re-run

The three growth-screened communities on the package-database models (jobs still running at the time
of writing; copy `*_mro_v2.tsv` into `results/rerun_rebuilt_pkgseq/smetana/` and run
`check_reproduction.py --write`).

Rebuilt models and intermediates remain on IBEX under
`${EQ_WORK_DIR}/reproducibility/repro-20261111/C_models/`.
