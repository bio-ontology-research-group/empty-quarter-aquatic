# Part E: biosynthetic gene clusters and gene cluster families

Run on 2026-11-12/13 on KAUST Shaheen III (Slurm) from the 211 package assemblies. The manuscript
reports the values produced here. `check_reproduction.py` exits 0 when the region counts equal
Table S9 for every genome, the GCF tables follow from the clustering file, and the manuscript text
states the same numbers.

## Steps

| Step | Script | Tool | Output in `results/` |
|---|---|---|---|
| Region prediction | `scripts/10_antismash.sbatch` | antiSMASH 8.0.2 (`--cb-general --cb-knownclusters --cb-subclusters --asf --pfam2go`, Prodigal gene finding) | `regions.tar.gz` (all 1,538 region GenBank files) |
| Region table | `scripts/30_region_summary.py` | | `regions.tsv`, `regions_per_genome.tsv` |
| Family clustering | `scripts/20_bigscape.sbatch` | BiG-SCAPE 2.0.0 (`--include_singletons --mix --alignment_mode auto --gcf_cutoffs 0.3,0.5,0.8`), Pfam-A 32.0 | `mix_clustering_c0.3.run.tsv`, `mix_c0.3.network`, run logs in `bigscape_2.0.0_logs/` |
| Seeded family assignment | `scripts/25_family_replicates.sbatch`, `scripts/26_select_replicate.py` | BiG-SCAPE 2.0.0 family assignment code, seeds 0 to 999, on the distances stored by the run | `family_replicates_c0.3.tsv.gz`, `family_replicates_summary.tsv`, `mix_clustering_c0.3.tsv` (seed 438) |
| Family summary | `scripts/40_gcf_summary.py` | | `gcf_membership.tsv`, `gcf_table.tsv`, `gcf_summary.tsv` |
| Categories and Fig. S10 | `scripts/50_gcf_figure.py` | | `gcf_categories.tsv`, `gcf_category_by_partition.tsv`, `bgc_category_by_class.tsv`, `figures/clean/figS10_gcf_summary.*` |

## Results

- antiSMASH: 1,538 regions in 211 genomes; the number of regions per genome equals Table S9 for all
  211 genomes.
- BiG-SCAPE 2.0.0 assigns families by affinity propagation, which starts from random noise without a fixed seed, so
  two runs of the same command on the same input can differ by a few families. The run of 20 December 2026 on Ibex
  (job 58160962) gave 835 GCFs. Repeating the family assignment with seeds 0 to 999 on the distances stored by that
  run gave 835 GCFs in 928 repeats, 836 in 17, 837 in 46, 838 in 8 and 840 in 1; 93.3 to 93.5% of GCFs are restricted
  to one site in every repeat (`family_replicates_summary.tsv`).
- The manuscript reports the lead author's archived run of 4 December 2025 with the same command: 836 GCFs; 581
  singletons (69.5%); 834 in one class; 822 in one genus; 255 multi-member GCFs, 241 of them in one genus and 199 at
  one site; 433 Site 59, 347 Site 60, 56 shared. Seed 438 gives all of these counts, and its family table is
  `mix_clustering_c0.3.tsv`, from which steps 40 and 50 produce the tables and Fig. S10. The archived family table
  itself is not in the package; the match is on these eleven counts.
- The BiG-SCAPE 1.1.5 run of November 2026 (768 GCFs, with MIBiG 3.1 and Pfam 35.0) is kept in
  `results/bigscape_1.1.5/` with its script `scripts/20_bigscape_1.1.5.sbatch`.

## Notes

- antiSMASH region files have the same names in different genomes. The clustering script prefixes each
  file with the genome key, because BiG-SCAPE identifies a cluster by its file name.
- The 12 broad categories are assigned by the rules in `50_gcf_figure.py`: a region with products of one
  category takes that category, a region combining PKS and NRPS products is `Hybrid`, and any other
  combination is `Multi-BGC region`. A genome without a GTDB genus name counts as its own genus.
