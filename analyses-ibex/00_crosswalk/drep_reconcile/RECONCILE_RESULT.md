# dRep species-cluster reconciliation (Site-59/60 aquatic catalog)

Slurm job 47759025 (account pi-hohndor, partition batch), node cn504-03, COMPLETED.
Output: /ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/00_crosswalk/drep_reconcile/drep_out

## Definitive answer
- dRep dereplicate, CheckM2 v1.1.0 --genomeInfo, dRep v3.6.2
  params: -pa 0.9 -sa 0.95 -nc 0.30 --S_algorithm ANImf -comp 50 -con 10
- Input distinct assemblies staged: 210
- Genomes passing comp>=50 / con<=10: 210 / 210 (none dropped; min comp 53.33%, max con 9.0%)
- Secondary (species-level) clusters = SGC/OTU count: **121**
  (confirmed three ways: Cdb unique secondary_cluster = 121; Wdb representatives = 121; Widb = 121)
- comparison_algorithm = ANImf, secondary threshold 0.05 (95% ANI)

=> Matches Methods 2.7.2 ("210 genomes -> 121 species-level OTUs"). 
=> Contradicts Results 3.3 ("211 genomes -> 106 SGCs"). 106 is wrong.

## Why 210, not 211 (root cause)
The crosswalk (00_crosswalk/crosswalk.tsv) has 211 data rows but only 210 unique
catalog_key values. catalog_key `31_MR59-100` is assigned to TWO different genomes:
  - genome MR59-10  (Kineococcus sp.)   <- mislabeled
  - genome MR59-100 (Bacillus sp026790065)
Both rows point to the same assembly/protein file (31_MR59-100.fasta / .faa). The true
MR59-10 assembly (37_MR59-10_bin1/bin2_metaflye.fasta) is never referenced. So the catalog
as encoded contains 210 distinct assemblies, and the dereplication input is 210.

The Methods 2.7.2 narrative ("one MAG exceeded the contamination threshold ... excluded",
implying 211 - 1 = 210) is NOT the actual reason for 210: under CheckM2 all 210 pass the
filter, and the dropped item is a WGS isolate genome (MR59-10), not a contaminated MAG.
The 211 vs 210 gap is a crosswalk duplicate-key bug, not a QC exclusion.

## run211 (canonical, after crosswalk fix) -- Slurm job 47762231 COMPLETED
The crosswalk was fixed: MR59-10's real assembly is 37_MR59-10_bin1
(/ibex/.../assemblies_tiannyu_2025/assembly_fasta/37_MR59-10_bin1_assembly.fa).
Added it to the 210-genome set -> 211 distinct assemblies. CheckM2 on MR59-10 only,
appended to the validated 210-genome genomeInfo. Same dRep params (-pa 0.9 -sa 0.95
-nc 0.30 --S_algorithm ANImf -comp 50 -con 10).
- MR59-10 quality: completeness 100.0%, contamination 0.71% -> PASSES the filter.
- Input genomes: 211; passing comp>=50/con<=10: 211/211 (none dropped).
- Secondary (species-level) clusters = SGC/OTU count: **122**
  (Cdb unique = 122; Wdb representatives = 122; Bdb = 211).
- MR59-10 (37_MR59-10_bin1.fa) forms its OWN singleton species cluster (18_0), a
  Kineococcus, so adding it adds exactly one cluster: 121 -> 122.
Output: /ibex/.../00_crosswalk/drep_reconcile/run211/drep_out

DEFINITIVE 211-genome count (canonical, post crosswalk fix): **211 genomes -> 122 species clusters**.
The 210->121 run is retained intact in .../drep_out for comparison.

## Recommendation
With the corrected crosswalk, keep **211 genomes -> 122 species clusters** as the authoritative number.
- Results 3.3: change "the 211 genomes were dereplicated into 106 species-level genome
  clusters (SGCs)" to "211 genomes ... 122 SGCs", and recompute the downstream SGC
  percentages (38.7% Bacilli, 16.0% Alpha, 7.5% both-method, etc.) against 122, since
  those were computed on the wrong 106 total.
- Methods 2.7.2: change "210 ... 121" to "211 ... 122" and DROP the inaccurate
  "one MAG exceeded the contamination threshold ... excluded" sentence: under CheckM2 all
  211 genomes pass comp>=50/con<=10. The earlier 210/121 arose only from the now-fixed
  crosswalk duplicate-key bug (MR59-10 collided with MR59-100); it is superseded.
