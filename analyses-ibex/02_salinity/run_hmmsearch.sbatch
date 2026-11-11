#!/bin/bash
#SBATCH --partition=batch
#SBATCH --job-name=osmo_kofam
#SBATCH --time=8:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=48G
#SBATCH --output=logs/hmm_%j.out
#SBATCH --error=logs/hmm_%j.err
: "${EQ_METAGENOMICS_SCRATCH:?set EQ_METAGENOMICS_SCRATCH; see analyses-ibex/env.example.sh}"
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
: "${IBEX_SCRATCH:?set IBEX_SCRATCH; see analyses-ibex/env.example.sh}"

set -euo pipefail
module load hmmer/3.3.2

BASE=${EQ_WORK_DIR}/02_salinity
HMM=${EQ_METAGENOMICS_SCRATCH}/databases/dram/kofam_profiles.hmm
FAADIR=${IBEX_SCRATCH}/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/EQ_MAG_TN_updated/MAG_protein_fasta
OUT=$BASE/hmmsearch
mkdir -p $OUT

for f in $FAADIR/*59-SR1*.faa; do
  name=$(basename $f .faa)
  echo "[`date`] hmmsearch $name"
  hmmsearch --cpu 32 -E 1e-5 --domtblout $OUT/${name}.domtbl $HMM $f > $OUT/${name}.log 2>&1
done
echo "[`date`] DONE"
