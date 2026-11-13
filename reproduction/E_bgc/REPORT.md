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
| Family clustering | `scripts/20_bigscape.sbatch` | BiG-SCAPE 1.1.5 (`--include_singletons --mix --mibig --cutoffs 0.30`), Pfam 35.0, MIBiG 3.1 | `mix_clustering_c0.30.tsv`, `mix_c0.30.network`, `mix_clans_0.30_0.70.tsv` |
| Family summary | `scripts/40_gcf_summary.py` | | `gcf_membership.tsv`, `gcf_table.tsv`, `gcf_summary.tsv` |
| Categories and Fig. 4 | `scripts/50_gcf_figure.py` | | `gcf_categories.tsv`, `gcf_category_by_partition.tsv`, `bgc_category_by_class.tsv`, `figures/clean/fig4_bgc.*` |

## Results

- antiSMASH: 1,538 regions in 211 genomes; the number of regions per genome equals Table S9 for all
  211 genomes.
- BiG-SCAPE: 768 GCFs; 519 singletons (67.6%); 766 in one class (99.7%); 753 in one genus (98.0%);
  708 restricted to one site (92.2%): 395 Site 59, 313 Site 60, 60 shared.

## Notes

- antiSMASH region files have the same names in different genomes. The clustering script prefixes each
  file with the genome key, because BiG-SCAPE identifies a cluster by its file name.
- The family table of the first analysis (836 GCFs) was not archived, so it cannot be compared family by
  family. The count depends on the Pfam release and the MIBiG reference set; this run uses Pfam 35.0 and
  MIBiG 3.1, the versions that BiG-SCAPE 1.1.5 was built for.
- The 12 broad categories are assigned by the rules in `50_gcf_figure.py`: a region with products of one
  category takes that category, a region combining PKS and NRPS products is `Hybrid`, and any other
  combination is `Multi-BGC region`. A genome without a GTDB genus name counts as its own genus.
