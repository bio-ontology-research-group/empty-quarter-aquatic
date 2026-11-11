# Part A re-execution: gene prediction, annotation, quality, taxonomy, dereplication

Re-run on 2026-11-11 on KAUST IBEX (Slurm) from the 211 package assemblies. `comparison.tsv` has one row
per manuscript quantity (259 rows) with the manuscript value, the shipped-table value and the re-run
value. `check_reproduction.py` rebuilds it from `results/` and exits 0 only when every difference is
listed, with its cause, in `expected_differences.tsv`. Versions are in `versions.tsv`.

## Status

| Status | Rows (259) |
|---|---|
| reproduced | 179 |
| reproduced within tolerance | 12 |
| differs | 21 |
| not re-run | 10 |
| informational | 7 |
| per-genome agreement rates | 29 |
| agreement below floor | 1 |

## What was re-run and what it gave

- **Gene prediction.** Prodigal (`-p single` for isolates, `-p meta` for MAGs) gives protein sets
  identical to the analysed ones for 211 of 211 genomes.
- **KOfam.** Targeted calls and best scores are identical (9,917 of 9,917 calls); full KofamScan 1.0a
  gives the same calls. The seven KOfam traits of the trait table are identical for all 211 genomes.
- **dRep 3.6.2.** 122 clusters with identical membership and representatives; 54 isolate-only, 56
  MAG-only and 12 mixed clusters.
- **CheckM2 1.1.0.** Identical for 209 of 211 genomes and within 0.5 points for all; quality tiers
  identical.
- **GTDB-Tk 2.5.2 (R226).** Class and genus identical for 211 of 211 genomes, species for 209.
  EQ60_MAG09 (*Sphingosinicella*) lies at the species radius (ANI 94.89 in the original run, 95.0 in the
  re-run) and receives a species name in the re-run; MR59-29 switches between two named *Psychrobacter*
  species. The manuscript reports the original assignments (98 genomes without a species name; 97 in
  the re-run).
- **Assembly statistics.** Length, N50 and GC match Tables S7 and S8. Contig counts differ for MR59-57
  (table 3, assembly 2) and MR59-82 (table 3, assembly 4).
- **Prokka 1.14.6** for all 211 genomes (input to part B).

## Differences and their causes

1. **Values that differed from the shipped tables** (the re-run agrees with the tables): completeness
   of the GUNC-flagged isolates (99.99 to 100), class means of CheckM2 completeness in Tables S7 and S8
   (MAG mean 90.02), sulfur-marker load of Site 59 Bacilli (1.42), and the genera of the 14 Site 60
   genomes with virB4/virD4 (ten genera).
2. **PF02788.** The 16 genomes and 18 copies are the genes that geNomad annotates with PF02788. A Pfam
   search with gathering thresholds finds the domain in 82 genomes; 53 of these carry the Form IV
   RuBisCO-like protein MtnW (K08965) and 11 carry RuBisCO proper (K01601).
3. **Phosphoribulokinase.** No genome passes the KOfam threshold for K00855; the six genomes with
   RuBisCO and phosphoribulokinase are defined by the reactions of the metabolic models.
4. **GC content.** The medians 46.9% and 59.6% compare the isolates with all 87 MAGs; P = 4.3e-7 with
   all 124 isolates (3.1e-7 in the original, which read 122).
5. **MR59-10.** Its class is Actinomycetes. It carries none of umuC, umuD, virB4/virD4, nirK/nirS or the
   Sox genes, and has kdpB. The shipped `sox_thiosulf = 1` for this isolate has no support; the
   complete-case fits exclude it.

## Not re-run

- Eight BV-BRC values (web service); KOfam proxies are in the notes column.
- CheckM v1 mean completeness (reference data not readable).
- HPEM-7/15 copy densities and the 18 excluded isolates (inputs outside the package).

Full outputs remain on IBEX under `${EQ_WORK_DIR}/reproducibility/repro-20261111/A_genomes/` and
`shared/A_genomes/`.
