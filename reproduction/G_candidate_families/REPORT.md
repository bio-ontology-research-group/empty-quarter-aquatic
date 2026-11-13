# Part G: candidate protein families (Text S2, Table S14 part B)

Run on 2026-11-13 on KAUST Shaheen III (Slurm) from the 124 package isolate assemblies. The manuscript
reports the values produced here. `check_reproduction.py` re-runs the linkage step from the shipped
tables and exits 0 when the supplement states the same numbers.

## Steps

| Step | Script | Tool and settings | Output in `results/` |
|---|---|---|---|
| Model gap themes | `scripts/05_gap_themes.py` | gapsmith reaction tables of the models rebuilt from the package proteins (part C); a theme is gap-flagged when unsupported reactions outnumber supported ones | `gap_themes.tsv` |
| Annotation | `scripts/10_prokka_npfam_mcl.sbatch` | Prokka 1.14.6, default settings | `prokka_genes.tsv.gz` |
| Reference search | same | DIAMOND 2.1.11 `blastp`, default settings, hypothetical and putative proteins against the novel metagenome protein families (`sequences_all.tgz`, 106,198 families, 19,931,768 sequences, SHA-256 `208ff1c1...f72e67`) | `all2npfam.tsv.gz` |
| Clustering | same | MCL 22.282, `--abc -I 2.0`, edge weight = percent identity | `mcl_clusters_all2npfam2.0.txt` |
| Linkage and chance expectation | `scripts/30_context.py` | window of 10 genes, keyword sets in `scripts/themes.py`, 10,000 simulations, seed 20261012 | `npf_clusters.tsv`, `recurring_families.tsv`, `member_links.tsv`, `summary.tsv` |

## Results

| | This run | First analysis |
|---|---|---|
| Hypothetical or putative proteins | 230,714 | 225,974 |
| Isolate proteins with a reference hit | 761 | 753 |
| Clusters with isolate proteins | 394 | 393 |
| Recurring families (at least 3 genomes) | 65 | 57 |
| Families with a linked member | 16 (10 sulfur, 5 osmolyte, 1 nitrogen) | 15 (11 sulfur, 3 osmolyte, 1 nitrogen) |
| Top family | NPF0085, 12 Site 59 genomes, 4 genes from *fdhD* | NPF0086, same genomes and position |

## Notes

- The first analysis recognised isolate proteins by a name pattern that missed the ten `rh` isolates and
  resolved the model of 86 of 101 genomes. This run uses the genome list and has a gap table for all 124
  isolates; this explains the larger number of recurring families.
- The sulfur theme is gap-flagged in all 124 genomes, so for sulfur the test reduces to the presence of
  a gene with a sulfur keyword within 10 genes.
- 11.8% of all hypothetical proteins lie within 10 genes of a gene of a gap-flagged theme. If members
  were placed independently, 33 of 65 families would have a linked member; 16 do. Members of a family
  share a conserved neighbourhood; treating each family as one unit, 8.8 families are expected to have
  at least half of their members linked and 11 do (P = 0.26). The linkage is therefore descriptive.
