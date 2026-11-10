# Dark-matter genomic-context analysis: Empty Quarter Sites 59/60

Genomic-context linkage and scoring for the dark (sequence- and structure-unannotated)
protein families across the aquatic culture genomes. The analysis reuses the existing
novel-protein-family clustering and the gapsmith metabolic models; it does not recompute
any clustering.

## Inputs reused
- Novel-protein-family clusters: mcl_clusters_all2npfam2.0.txt (393 families, built from
  prokka hypothetical/putative proteins sharing IMG/NR npfam reference families).
- Gapsmith metabolic models and -all-Reactions.tbl gene-support tables (210 genomes).
- Prokka GFFs for gene order and per-gene functional annotation.
- Crosswalk for site assignment.

## What was testable
- Recurring dark families (>=3 distinct genomes): 57 of 393, covering 363 member proteins
  across 101 genomes (77 Site 59, 24 Site 60).
- Family clustering covers the isolate-WGS genomes only (prokka-keyed). The MAG dark set
  (the 161,602-protein, 63.2% fraction) uses Prodigal identifiers and is not part of this
  family clustering, so this linkage is restricted to the isolate genomes.

## Gap themes (from gapsmith Reactions.tbl)
A theme was gap-flagged in a genome when its pathway reactions had no good_blast support, or
unsupported steps outnumbered supported ones (a bare any-unsupported-step rule did not
discriminate, since every broad theme carries some unsupported reaction). Gap-flagged genome
counts of the 86 parsed: sulfur 86, nitrogen 78, carbon fixation 48, osmolyte 9. Sulfur is
the universally incomplete theme, consistent with the paper organosulfur scavenging and
sulfur-cycling emphasis.

## Genomic-context linkage and scoring
For each dark-family member, gene order on its contig was reconstructed from the prokka GFF,
and the member was tested for a theme-annotated gene within 10 genes on the same contig,
restricted to themes gap-flagged in that genome. Score =
n_genomes x proximity_consistency x (0.25 + baseline-corrected site enrichment), where site
enrichment measures deviation of the family S59 fraction from the 77:24 universe baseline.

- 63 member-to-theme proximity links within 10 genes.
- 15 of 57 families got a gap-theme link.
- Per-theme rollup: sulfur 11 families / 55 links, osmolyte 3 families / 5 links,
  nitrogen 1 family / 3 links. No carbon-fixation family linked.

## Top candidates
NPF0086  12 genomes  S59 12/S60 0  sulfur     consistency 1.0  score 6.74
NPF0068  16 genomes  S59 14/S60 2  osmolyte   consistency 1.0  score 6.36
NPF0100  10 genomes  S59 10/S60 0  sulfur     consistency 1.0  score 5.62
NPF0107   9 genomes  S59  9/S60 0  sulfur     consistency 1.0  score 5.06
NPF0109   9 genomes  S59  9/S60 0  sulfur     consistency 1.0  score 5.06
NPF0121   9 genomes  S59  9/S60 0  sulfur     consistency 1.0  score 5.06
NPF0147   5 genomes  S59  1/S60 4  sulfur     consistency 1.0  score 4.94
NPF0161   3 genomes  S59  0/S60 3  sulfur     consistency 1.0  score 3.75
NPF0193   3 genomes  S59  0/S60 3  osmolyte   consistency 1.0  score 3.75

NPF0086 is the strongest: 12 Site-59 isolate genomes, every member four genes from a
sulfur-handling gene (verified case: a dark protein four genes downstream of the sulfur
carrier protein FdhD inside a conserved formate-dehydrogenase / NADP-hydrogenase
neighborhood). The sulfur anchor set includes sulfur-carrier and sulfur-cofactor genes, so
the linkage is to sulfur-handling machinery broadly rather than only the core Sox or
sulfate-reduction pathways. NPF0161 and NPF0193 are Site-60-restricted candidates linked to
sulfur and osmolyte genes.

## Results-paragraph text (house style)
Genomic-context linkage assigned a candidate function to 15 of 57 recurring dark protein
families. Sulfur-handling neighborhoods dominated, with 11 families and 55 member proteins
sitting within 10 genes of a sulfur-pathway gene gap-flagged in the same genome, against 3
osmolyte and 1 nitrogen family. The leading family, conserved across 12 Site-59 isolate
genomes, places its members a fixed 4 genes from a sulfur-carrier gene in a formate
dehydrogenase neighborhood, and 4 of the 15 linked families are restricted to Site 60.

## Limitations
These are computational candidates from synteny and gap-filled metabolic context, with no
wet-lab validation. The family clustering covers isolate-WGS genomes only, so the 63.2% MAG
dark fraction is outside this linkage. Theme anchors rest on prokka keyword annotation and on
gapsmith pathway assignment, and proximity does not establish functional coupling.

## Files
- stage1_families.tsv / stage1_member_index.json recurring families and member index.
- stage2_genome_gap_themes.tsv / stage2_gap_themes.json per-genome gap themes.
- stage3_anchor_counts.json / stage3_member_links.tsv anchor genes and proximity links.
- stage4_ranked_families.tsv / stage4_ranked_families_annotated.tsv ranked families.
- stage4_theme_rollup.tsv per-theme rollup.
- scripts/dm_context.py pipeline.
