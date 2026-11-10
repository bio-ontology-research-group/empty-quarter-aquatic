#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --job-name=osmo_kofam
#SBATCH --time=8:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=48G
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/02_salinity/logs/hmm_%j.out
#SBATCH --error=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/02_salinity/logs/hmm_%j.err

set -euo pipefail
module load hmmer/3.3.2

BASE=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/02_salinity
HMM=/ibex/scratch/projects/c2014/rob/metagenomics/databases/dram/kofam_profiles.hmm
FAADIR=/ibex/scratch/projects/c2014/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/EQ_MAG_TN_updated/MAG_protein_fasta
OUT=$BASE/hmmsearch
mkdir -p $OUT

for f in $FAADIR/*59-SR1*.faa; do
  name=$(basename $f .faa)
  echo "[`date`] hmmsearch $name"
  hmmsearch --cpu 32 -E 1e-5 --domtblout $OUT/${name}.domtbl $HMM $f > $OUT/${name}.log 2>&1
done
echo "[`date`] DONE"
