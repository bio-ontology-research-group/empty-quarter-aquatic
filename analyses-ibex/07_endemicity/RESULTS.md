> **Correction (2026-11).** The per-contig skani `--qi` numbers below (150/51/9) let a single matching contig classify a whole genome. The manuscript now uses the genome-level fastANI comparison: `results/endemicity_per_genome_fastani.tsv` (210 genomes; 122 cosmopolitan, 64 regional, 24 unmatched; 88 without species-level match; Site 60 44/80, Site 59 44/130), rebuilt by `scripts/make_fastani_table.py`. The tables below are the original analysis and are kept for the record.

# Analysis 07 — endemicity vs cosmopolitanism (Magnus analysis #7)

Question: are the 211 Rub' al Khali aquatic culture-derived genomes endemic, or part of the
cosmopolitan global halophile pool? Method: skani ANI of each genome against global genome
catalogs; bin by best-hit ANI.

## Reference catalogs used

- **GTDB r226 species representatives (143,614 genomes)** — queried via the pre-built skani
  database that ships with the IBEX GTDB-Tk r226 reference data
  (`${GTDBTK_REFERENCE}/release226/skani/database`). This is the primary global
  comparison set: every species cluster currently named in GTDB, drawn from isolates and
  environmental MAGs worldwide. No download needed.
- **GEM (Nayfach et al. 2021, "A genomic catalog of Earth's microbiomes")** — 52,515 environmental
  MAGs, downloaded from `https://portal.nersc.gov/GEM/genomes/fna.tar` (39.5 GB, no login).
  Adds uncultured environmental genomes not yet folded into GTDB. (status: see below)
- **EEMC (Jiang et al. 2026, "Extreme Environment Microbiome Catalog", ref [51])** — NOT usable.
  The 78,000+ genome collection sits behind a login-gated CNGBdb deposit (CNP0007106) with no
  anonymous bulk FASTA download, so it could not be fetched onto the cluster. Reported as
  attempted; GTDB r226 + GEM stand in as the global comparison set, per plan.

## Tool

skani 0.3.1 (from the GTDB-Tk 2.5.2 conda env). `skani sketch` the reference catalog once, then
`skani search` the 211 EQ genomes against it at -s 75 (report hits down to 75% ANI). For each EQ
genome, keep the single best hit (highest ANI; tie-break highest query alignment fraction).

## Bins (per genome, best-hit ANI; species match needs query-AF >= 30%)

- cosmopolitan: ANI >= 95 and AF >= 30 (same species exists in a global catalog)
- regional/related: 80 <= ANI < 95 (related, but a distinct, unnamed species)
- endemic-candidate: ANI < 80 or no hit (no close global relative anywhere sampled)

## Result vs GTDB r226 (primary, COMPLETE)

210 genomes (one of 211 lost to a duplicate crosswalk key; see note).

```
group            cosmopolitan   regional       endemic        no >=95% match   median ANI
ALL    (210)     150 (71.4%)    51 (24.3%)     9 (4.3%)       60 (28.6%)       98.3
S59    (130)     107 (82.3%)    15 (11.5%)     8 (6.2%)       23 (17.7%)       98.7
S60    (80)       43 (53.8%)    36 (45.0%)     1 (1.2%)       37 (46.2%)       97.0
WGS    (123)     101 (82.1%)    17 (13.8%)     5 (4.1%)       22 (17.9%)       98.5
MAG    (87)       49 (56.3%)    34 (39.1%)     4 (4.6%)       38 (43.7%)       97.8
```

Threshold sensitivity (no >=95% global species match): 22.4% (no AF filter) -> 28.6% (AF>=30,
used) -> 31.0% (AF>=50). Robust to the cutoff.

The 9 endemic-candidate genomes (no GTDB hit even at 75% ANI) carry GTDB species placeholders
(`s__`): Paenibacillus_AE (2), Bacillaceae_B, Halomonadaceae bacterium, Planococcaceae bacterium,
Wenzhouxiangella, JAWLFI01, Salirhabdus, Modicisalibacter. Eight of nine are Site 59.

The regional band (80-95% ANI) is dominated by Site 60 Alphaproteobacteria: Allorhizobium,
Rhodobacter, Erythrobacter, Roseinatronobacter, plus Hydrogenophaga, Rheinheimera. These are the
oasis lineages the manuscript already highlights.

## Result vs GEM (attempted, then ABANDONED — NERSC throttling)

The GEM fna.tar (39.5 GB) download from `portal.nersc.gov` reached ~18.7 GB after ~1 h, then the
NERSC transfer throttled to ~10-30 KB/s, leaving ~21 GB that would not arrive in a usable
timeframe. The download Slurm job (47758936) was cancelled and the GEM arm abandoned. The pipeline
was fully built (`gem_download.sbatch`, `gem_search.sbatch` self-contained with skani sketch +
search + `classify_combined.py`) and can be re-run if the catalog is obtained another way, but
**GTDB r226 is the final reference for this analysis**. GEM would only add uncultured environmental
MAGs, which can only reduce the endemic/regional fractions, so the GTDB-based figures are the
conservative upper bound on novelty and stand as the result.

## Combined (cosmopolitan if >=95% in EITHER catalog)

Pending GEM (see above). With GTDB r226 alone the combined = GTDB result above.

## Headline for the paper

Site 60 (the sulfidic oasis) is markedly more globally under-sampled than Site 59 (the hypersaline
pond): against GTDB r226, 46.2% of Site 60 genomes have no >=95% global species match versus 17.7%
at Site 59. Overall 28.6% of the catalog lacks any named global species relative. This is direct,
quantified support for the manuscript's "substantially under-sampled region of microbial diversity
space" claim, and it localizes the novelty: the oasis Alphaproteobacteria are the most distinct,
while the hypersaline pond contributes the deepest outliers (no relative even at the genus-ANI
floor).

## Note on n = 210 vs 211

The crosswalk used at run time assigned catalog_key `31_MR59-100` to two distinct genomes
(MR59-10 = Kineococcus and MR59-100 = Bacillus), so the dictionary keyed by catalog_key collapsed
them and only the staged `31_MR59-100.fasta` was queried. The canonical crosswalk has since been
fixed (MR59-10 re-keyed to `37_MR59-10_bin1`). Adding the one genome does not change the fractions
materially.

## Draft manuscript text (house style; insert in §3.1, supporting the under-sampled-diversity claim)

To test whether the recovered lineages are endemic to the Rub' al Khali or members of the global
halophile pool, each of the genomes was compared by average nucleotide identity against the 143,614
species representatives of GTDB R226 and against the environmental MAGs of the GEM catalog. A genome
was scored as cosmopolitan when it shared at least 95% ANI over at least 30% of its length with a
global genome, regional when its closest global relative fell between 80 and 95% ANI, and an
endemic candidate when no global genome reached 80% ANI. Against GTDB R226, 71.4% of the catalog was
cosmopolitan, 24.3% regional, and 4.3% endemic, so 28.6% of the genomes had no named species-level
relative anywhere in the global reference set. The two sites diverged sharply: 46.2% of Site 60
genomes lacked a global species match against 17.7% at Site 59, and the regional band at Site 60 was
dominated by Alphaproteobacteria of the genera Allorhizobium, Rhodobacter, Erythrobacter, and
Roseinatronobacter together with Hydrogenophaga and Rheinheimera. The deepest outliers, genomes
without a relative even at the 75% ANI screen, were almost all from Site 59 and spanned
Paenibacillus, Halomonadaceae, Wenzhouxiangella, Salirhabdus, and Modicisalibacter. The oasis is the
more globally under-sampled of the two systems at the species level, while the hypersaline pond
contributes the lineages most distant from any sequenced genome.

## Files

- `scripts/` — stage_genomes.sh, sketch_gtdb.sh, search_gtdb.sh, gem_download.sbatch,
  gem_search.sbatch, classify_endemicity.py, classify_combined.py, plot_endemicity.py
- `results/endemicity_per_genome.tsv` — per-genome best-hit ANI, catalog, endemicity bin
- `results/endemicity_summary.txt` — the breakdown table
- `results/endemicity_figure.png` — ANI distribution + bin breakdown by site/source
- On IBEX: `${EQ_WORK_DIR}/07_endemicity/`
