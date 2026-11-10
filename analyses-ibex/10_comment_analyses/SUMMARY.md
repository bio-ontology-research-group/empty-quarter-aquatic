# Comment-resolution protein/KO scans (IBEX, 2026-06-24)

HMMER hmmsearch against KOfam profiles for the target KOs over all 211 proteomes (paths from
crosswalk); seqkit stats on assemblies (209 of 211 found; 2 missing in missing_asm.txt).
KO thresholds in ko_thresh.tsv. Per-genome tables: A_photosystem, B_cbb, D_potassium_saltout,
E_sulfur_load, seqstats; raw hits in all_hits.tsv.

## A — photosystem / cyanobacteria (comment 15)
oxygenic photosystem genes (psbA/B/C/D, psaA/B): 0 of 211 genomes. Cyanobacteria: 0 of 211.
Anoxygenic reaction-centre (pufL/pufM): 10 of 211. Confirms no oxygenic/cyanobacterial
photosynthesis; only autotrophic carbon-fixation route is the Calvin-Benson cycle.

## B — CBB diagnostic rbcL + phosphoribulokinase (comment 18)
form I rbcL (K01601): 11 genomes. prkB (K00855) by HMM: 0 -> DETECTION FAILURE (the KOfam K00855
profile did not recover PRK at threshold). The gapsmith FBA models DO contain PRK: 6 genomes are
cbb_competent (RuBisCO + phosphoribulokinase + Calvin-Benson flux in a viable cell), all Site 60
(14_MR60-28, 41_MR60-2, FLYE-CONCOCT-60-BF1_28, METAMDBG-CONCOCT-60-WR1_4,
METAMDBG-MaxBin2-60-BF1.006, METAMDBG-MetaBAT2-60-MD1.9). PRK co-occurrence therefore confirmed
from the metabolic models, not the raw HMM. RuBisCO is form I (K01601), not form-IV-like.
Paper edit relies on the FBA result.

## C — culturability traits (comment 21)
WGS isolates n=122: median GC 46.86%, median 4.196 Mb, median 1.0 contig.
MAG n=87: median GC 59.57%, median 3.958 Mb, median 19.0 contigs.
GC isolate-vs-MAG Mann-Whitney p=3.07e-7. Median GC by site: S59 49.86%, S60 59.84%.
Confirms Robert's numbers; culturability associates with lower GC at similar genome size.

## D — potassium uptake / salt-in vs salt-out (comment 26)
Site 59 (n=131): K+ uptake (Trk/Ktr/Kdp/Kup) 131/131 (100%); ectoine or betaine biosynthesis
110/131 (84.0%); both 110/131 (84.0%). Mixed strategy: universal potassium-handling capacity
alongside compatible-solute synthesis, salt-out pole, not an obligate salt-in proteome.

## E — sulfur-gene load vs sediment sulfur (comment 8)
S-gene load (count of sulfur-cycle KOs): S59 n=131 mean 0.916 (med 1); S60 n=80 mean 2.750
(med 2); Mann-Whitney p=1.15e-8. Site 60 carries MORE sulfur-cycle genes despite far LOWER
solid-phase sulfur -> inverse relationship (paper's sulfur sink vs flux). Phylogeny control:
within Gammaproteobacteria S59 0.51 vs S60 2.50 (p=3.46e-5, holds); within Bacilli 1.41 vs 1.58
(p=0.44, not significant). Inverse pattern partly structured by lineage replacement.
