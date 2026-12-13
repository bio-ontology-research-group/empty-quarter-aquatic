# Part F: sequence and structure annotation of protein families (Text S2, Fig. S10, Table S14)

Run on 2026-11-12/13 on KAUST Shaheen III (Slurm) from the 211 package proteomes. The manuscript
reports the values produced here. `check_reproduction.py` exits 0 when Table S14 follows from the
per-representative table, the four classes follow from the two searches, and the supplement states
the same numbers.

## Steps

| Step | Script | Tool and settings | Output |
|---|---|---|---|
| Clustering | `scripts/10_cluster.sbatch` | MMseqs2 13.45111 `easy-cluster --min-seq-id 0.9 -c 0.8 --cov-mode 0 --cluster-mode 0`, isolates and MAGs separately | representatives (work area) |
| Sequence search | `scripts/10_cluster.sbatch` | DIAMOND 2.1.11 `blastp --sensitive -e 1e-5 --max-target-seqs 1`, UniProtKB/Swiss-Prot release 2026_04 | Swiss-Prot hit per representative |
| Structure search | `scripts/20_prostt5_search.sbatch` | Foldseek 10.941cd33: ProstT5 3Di prediction (`createdb --prostt5-model`), `search` against AFDB50 (version 6), default settings | 126 result files (13 GB, work area) |
| Summary | `scripts/30_summarize.py`, `31_summarize.sbatch` | structural match = best hit by bit score with identity > 0.60 and query coverage > 0.80 | `results/representatives.tsv.gz`, `results/summary.tsv` |
| Table S14 | `scripts/40_table_s14.py` | | `results/table_s14.tsv` |
| Fig. S10 | `scripts/generate_clean_figures.py` (`generate_fig10_dark_matter`) | | `figures/clean/fig10_dark_matter.*` |

The structure search ran as 21 array tasks on 192-core nodes (about 39,000 core hours).

## Results

| | Isolates | MAGs |
|---|---|---|
| Proteins | 501,564 | 327,958 |
| Representatives (90% identity) | 247,401 | 255,729 |
| Swiss-Prot hit | 178,297 (72.1%) | 167,304 (65.4%) |
| AFDB50 structural match | 128,391 (51.9%) | 124,210 (48.6%) |
| Both | 99,260 (40.1%) | 92,453 (36.2%) |
| Sequence only | 79,037 (31.9%) | 74,851 (29.3%) |
| Structure only | 29,131 (11.8%) | 31,757 (12.4%) |
| Neither | 39,973 (16.2%) | 56,668 (22.2%) |

## Notes

- The first analysis reported 243,591 and 255,763 representatives, 57.6% Swiss-Prot and 64.5% AFDB50
  matches for the isolates, and a structure search of 933 MAG proteins only. Its search settings and
  database releases were not archived. This run searches every representative of both catalogues.
- The DIAMOND settings are the choice of this run (the first analysis did not record them).
- Lengths exclude the stop symbol.
- Candidate protein families (`394` NPF clusters, `65` recurring in >=3 genomes) were re-executed separately in Part G (`reproduction/G_candidate_families/`). Both Part F and Part G are archived auxiliary analyses omitted from the revised manuscript supplement.
