# Part D: genus inventories of the three workflows (Table 2, Fig. 2, Fig. S4)

Run on 2026-11-12/13 on KAUST Shaheen III (Slurm). The manuscript reports the values produced here.
`check_reproduction.py` rebuilds the inventories from the shipped tables and exits 0 when Table 2, the
Venn sectors and the PERMANOVA statistics in the manuscript equal the regenerated values.

## Steps

| Step | Script | Tool and settings | Output in `results/` |
|---|---|---|---|
| EC read profiles | `scripts/10_kraken_bracken.sbatch` | minimap2 2.28 and Samtools 1.21 (GRCh38 depletion), Kraken 2 2.1.3 with the Standard PlusPF-8 database `k2_pluspf_08gb_20250402`, Bracken 2.9 (`-l G -r 300 -t 10`) | `kraken/<library>/` |
| NCBI to GTDB genus names | `scripts/20_ncbi_gtdb_genus_map.py`, `21_genus_map.sbatch` | GTDB R226 metadata; majority GTDB genus of the genomes carrying an NCBI genus name | `ncbi_to_gtdb_genus.tsv` |
| ES amplicons | `scripts/30_ampliseq.sbatch` | nf-core/ampliseq 2.14.0, primers 341F/785R, `--illumina_novaseq`, SBDI-GTDB R10-RS226-1, `--skip_qiime --skip_barrnap --skip_tse` | `ampliseq/` (ASV table, taxonomy, sequences, DADA2 read counts) |
| ES genus table | `scripts/30_es_genus_table.py` | ASVs with a genus assignment | `es_genus_counts.tsv`, `es_summary.tsv` |
| Inventories and Table 2 | `scripts/40_genus_inventories.py` | presence = at least one read (ES), Bracken estimate above zero (EC), Sanger 16S genus of an isolate (IC, Table S6) | `genus_presence.tsv`, `table2_counts.tsv`, `venn_counts.tsv`, `per_sample_metrics.tsv`, `names_not_in_gtdb.tsv` |
| Statistics | `scripts/50_permanova.R` | vegan `adonis2` (specimen + workflow, labels permuted within specimens; 7,776 and 216 allocations enumerated) and `betadisper` (9,999 permutations, seed 20261012) on binary Jaccard distances | `permanova.tsv`, `pcoa_coordinates.tsv` |
| ES composition and chemistry | `scripts/65_composition_chemistry.py` | phylum and genus read shares, unclassified ASVs per rank, chemistry of the six submerged samples (Tables S2, S3) | `es_phylum_percent.tsv`, `es_genus_percent.tsv`, `es_unclassified_by_rank.tsv`, `chemistry_six_samples.tsv` |
| ASV tree | `scripts/35_asv_tree.sbatch` | MAFFT 7.526 (`--auto`), FastTree 2.1.11 (`-nt -gtr -gamma`) | `ASV_tree.nwk` |
| Diversity (Table S5, Fig. S3) | `scripts/70_diversity.R` | vegan: rarefaction to 110,746 reads (seed 20261012), richness, Chao1, Shannon, Simpson; `adonis2` on Bray-Curtis (site, then microhabitat); unweighted UniFrac of the six submerged samples, principal coordinates, `envfit` | `table_s5.tsv`, `diversity_stats.tsv`, `bray_pcoa.tsv`, `unifrac_unweighted.tsv`, `unifrac_pcoa.tsv`, `unifrac_envfit.tsv` |
| Fig. S3 | `scripts/75_figure_s3.py` | | `figures/clean/figS3_alphadiv_unifrac.*` |
| Figures | `scripts/60_figures.py` | | `figures/clean/fig2_cultivation.*`, `figS4_sample_venn.*` |

## Results

| | Site 59 | Site 60 |
|---|---|---|
| ES genera (phyla) | 1,015 (38) | 312 (42) |
| IC genera (phyla) | 28 (4) | 13 (3) |
| EC genera (phyla) | 1,166 (27) | 781 (24) |
| EC genera absent from ES | 894 (76.7%) | 735 (94.1%) |
| PERMANOVA R2, P (workflow labels permuted within specimens, complete enumeration) | 0.373, 0.0008 | 0.523, 0.0278 |
| PERMDISP P | 0.199 | 0.684 |

## Notes

- The input tables of the first analysis were not archived. Its figure gave the same structure
  (Site 59 sectors 1,066 / 247 / 18 / 7 / 2 / 983; here 743 / 255 / 17 / 9 / 2 / 885).
- The Kraken 2 database of the first analysis was not recorded. This run uses the public Standard
  PlusPF-8 build of April 2025.
- The amplicon run reproduces the phylum and genus proportions of the first analysis within about one
  percentage point (for example Bipolaricaulota 34.4% in `59-MR-WR1`, Zixibacteria 26.7% and
  Desulfobacterota 11.3% in `60-MR-MD2`). DADA2 keeps 110,746 to 876,513 non-chimeric reads per sample
  (`ampliseq/DADA2_stats.tsv`), about half of the 214,196 to 1,688,424 listed for the first run, whose
  settings were not archived; one lane (`L002`) of each library exists. Table S5, Fig. S3 and the text
  report the values of this run.
- The unweighted UniFrac ordination uses principal coordinates: with six samples NMDS reaches zero stress
  and has no unique solution. Chemistry values are standardised separately within waters (mg/L) and
  sediments (g/kg) before `envfit`. Chloride, sodium, sulfur and total nitrogen fit best (R2 0.94 to 1.00);
  the first analysis reported Mg, total carbon, total nitrogen and K (0.86 to 0.93) with unrecorded scaling.
- One sample name per sample is used across workflows. The two EC libraries of `59-SR1` are pooled. The
  Site 60 sediment sample is labelled `MD1` in the EC library sheet and `MD2` in the amplicon and isolate
  sheets.
- In library `01_60-WR1`, 57% of reads are assigned to one database strain of *Photobacterium
  leiognathi* although no genome of that genus was assembled from the library. The inventories are
  presence/absence, so this adds one genus name.
- Two isolate names have no GTDB genus (`Parengyodontium`, a fungus, and one `uncultured` hit) and are
  left out of the IC inventory.
