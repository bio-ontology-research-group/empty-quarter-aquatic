# Part B re-execution: phylogeny, trait regression, pangenomes, endemicity, replicons, mobile elements

Re-run on 2026-11-11 on KAUST IBEX (Slurm) and locally. Inputs were the 211 package assemblies and
protein sets, the shipped trait tables, and the dRep clusters and taxonomy in `provenance/evidence/`.
Every staged file matched the SHA-256 in `data/genome_files.tsv` (422 of 422). `comparison.tsv` has one
row per manuscript quantity. `check_reproduction.py` rebuilds it from `results/`; with `--run-r` it also
re-executes `fit_traits.R` on the shipped inputs (needs R with phylolm and caper). It exits 0 only when
every difference is listed, with its cause, in `expected_differences.tsv`.

## Status

| Status | Manuscript quantities (396) |
|---|---|
| reproduced | 247 |
| reproduced within tolerance (tolerance in the note column) | 66 |
| differs | 45 |
| not re-run | 15 |
| informational (computed, value not stated in the manuscript) | 23 |

The 48 `--run-r` rows: 7 identical, 41 within 1e-6.

## What was re-run

1. **Phylogeny.** GTDB-Tk 2.5.2 (R226) `identify` and `align`; the alignment is byte-identical to the
   original. FastTree 2.1.11 `-lg -gamma` (the settings in the original log) gives a tree byte-identical
   to the shipped tree. FastTree `-wag` gives a Robinson-Foulds distance of 10 of 188 splits. All 80
   class, genus, species-cluster and replicon-trio groups are monophyletic in every tree.
2. **Trait regression (Table 4, Table S12).** `fit_traits.R` unchanged; it reproduces locally to 1e-6 and
   on IBEX except for the Kdp fit (0.1866/0.5496 against 0.1916/0.5439, two nearby optima).
   `phylo_stats2.R` sets no seed, so it was run with 50 seeds; all values lie within the seed ranges
   except cysteate D (0.191 against a maximum of 0.190). Every significance statement holds on the
   shipped, rebuilt LG and WAG trees. On the WAG tree the type IV secretion coefficient is 1.287
   (P = 0.0204, q = 0.204).
3. **Pangenomes.** Prokka 1.14.6 on the 44 genus assemblies, Panaroo 1.5.2 `--clean-mode strict`, and
   Roary 3.13.0 `-i 95 -cd 95` on the new and the original GFFs. The original GFFs reproduce the original
   family counts to within 5 families.
4. **Endemicity.** skani 0.3.1 against the 143,614 GTDB R226 species representatives, in the original
   per-contig mode (`--qi`) and at genome level; fastANI 1.34 against each genome's 10 best skani
   candidates; genus and species-cluster sharing recounted.
5. **Replicons and mobile elements.** geNomad 1.12.0 (database 1.9), DefenseFinder 3.0.0 (models 3.1.0)
   and CRISPRCasTyper 1.8.0 on all 211 genomes. For the 234-kb replicon: minimap2 synteny, Prokka gene
   map, KofamScan 1.0a, MMseqs2 reciprocal best hits, read depth, junction-spanning reads and
   re-alignment to the RAK-PR hifiasm assemblies.

## What reproduced

- 79 of 84 genera are restricted to one site (94.0%); 4 of 122 species clusters span both sites.
- skani in per-contig mode gives 150/51/9 and 60 of 210 (Site 60 37/80, Site 59 23/130).
- RuBisCO: 16 genomes (5 at Site 59, 11 at Site 60), 18 copies, 4 on plasmids; the Site 59 copies are
  chromosomal. All nifD and nifK copies are chromosomal.
- The replicon: lengths and plasmid scores; collinear circular permutation at 99.998% identity; 49 shared
  KOs and no conjugation genes; an 8-gene CBB operon and a 21-gene hydrogenase region over 29.1 kb; the
  RAK-PR alignments (298,539 and 296,630 bp; 233,977 identical bases); reads spanning the circular
  junction of each replicon.
- Defence-system and CRISPR statistics are identical to the original outputs.

## Differences and their causes

1. **Endemicity.** The original run queried each contig separately, so one matching contig classified
   the whole genome. Genome-level fastANI gives 122 cosmopolitan, 64 regional and 24 unmatched genomes;
   88 of 210 (41.9%) lack a species match (Site 60 44/80, 55.0%; Site 59 44/130, 33.8%).
2. **Tools as run.** FastTree used LG+CAT with Gamma20; the pangenomes used Roary 3.13.0; geNomad was
   1.12.0; the reference comparison used skani; seven Site 59 genera have at least five genomes.
3. **Pangenome gene content.** All five *Marinobacter* genomes carry imuB and ectAB (four carry ectC).
   *Halomonas* umuD and *Salinivibrio* imuA are not annotated by Prokka; an adjacent ORF is the likely
   gene in both cases.
4. **Defence systems.** Gammaproteobacteria isolates differ between sites in CRISPR arrays (P = 0.0075)
   and spacers (P = 0.025).
5. **Replicon details.** 216 is the geNomad gene count of one replicon (reciprocal best hits: 232); sox
   copies are 81, of which 80 chromosomal; conjugation genes are 765 (195 plasmid, 570 chromosomal); the
   K01601 E-value is 2e-109.
6. **Table 4.** Denominators of 130 and 131 are mixed; the number of finite tests and the RuBisCO fit
   depend on the seed.

## Not re-run

- **Table 2, Fig. 2 and the PERMANOVA/PERMDISP.** The Kraken2/Bracken profiles of the nine enrichment
  metagenomes, the GTDB-classified amplicon table, the GTDB-harmonised isolate genus list and the
  statistics code are not available. The raw reads exist.
- **Biosynthetic gene cluster family counts.** No antiSMASH or BiG-SCAPE output exists.

Bulky intermediates remain on IBEX under `${EQ_WORK_DIR}/reproducibility/repro-20261111/B_comparative/work/`.
Versions are in `versions.tsv`.
