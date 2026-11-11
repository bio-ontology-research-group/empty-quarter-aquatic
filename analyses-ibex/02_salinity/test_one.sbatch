#!/bin/bash
#SBATCH --partition=debug
#SBATCH --job-name=osmo_test
#SBATCH --time=00:25:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=logs/test_%j.out
#SBATCH --error=logs/test_%j.err
: "${EQ_METAGENOMICS_SCRATCH:?set EQ_METAGENOMICS_SCRATCH; see analyses-ibex/env.example.sh}"
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
: "${IBEX_SCRATCH:?set IBEX_SCRATCH; see analyses-ibex/env.example.sh}"

set -euo pipefail
module load hmmer/3.3.2
BASE=${EQ_WORK_DIR}/02_salinity
HMM=${EQ_METAGENOMICS_SCRATCH}/databases/dram/kofam_profiles.hmm
FAA=${IBEX_SCRATCH}/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/EQ_MAG_TN_updated/MAG_protein_fasta/METAMDBG-MaxBin2-59-SR1-150.007.faa
OUT=$BASE/hmmsearch
mkdir -p $OUT
echo "[`date`] start test"
hmmsearch --cpu 16 -E 1e-5 --domtblout $OUT/METAMDBG-MaxBin2-59-SR1-150.007.domtbl $HMM $FAA > $OUT/test.log 2>&1
echo "[`date`] done; hits:"
grep -vc '^#' $OUT/METAMDBG-MaxBin2-59-SR1-150.007.domtbl
