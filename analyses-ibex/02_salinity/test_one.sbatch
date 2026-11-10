#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --partition=debug
#SBATCH --job-name=osmo_test
#SBATCH --time=00:25:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/02_salinity/logs/test_%j.out
#SBATCH --error=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/02_salinity/logs/test_%j.err

set -euo pipefail
module load hmmer/3.3.2
BASE=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/02_salinity
HMM=/ibex/scratch/projects/c2014/rob/metagenomics/databases/dram/kofam_profiles.hmm
FAA=/ibex/scratch/projects/c2014/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/EQ_MAG_TN_updated/MAG_protein_fasta/METAMDBG-MaxBin2-59-SR1-150.007.faa
OUT=$BASE/hmmsearch
mkdir -p $OUT
echo "[`date`] start test"
hmmsearch --cpu 16 -E 1e-5 --domtblout $OUT/METAMDBG-MaxBin2-59-SR1-150.007.domtbl $HMM $FAA > $OUT/test.log 2>&1
echo "[`date`] done; hits:"
grep -vc '^#' $OUT/METAMDBG-MaxBin2-59-SR1-150.007.domtbl
