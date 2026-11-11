#!/bin/bash
#SBATCH --job-name=reproA_prokka
#SBATCH --partition=batch
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --array=1-211%50
# Prokka annotation (Methods: v1.14.6) of each assembly; the GFF3 files are the Panaroo input of the
# intra-genus pangenomes (part B). Locus tags are AQ001..AQ211 in keys.txt order.
set -euo pipefail
: "${REPRO_A_WORK:?set REPRO_A_WORK, see reproduction/env.example.sh}"
K=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$REPRO_A_WORK/keys.txt")
O=$REPRO_A_WORK/prokka; mkdir -p "$O"
[ -s "$O/$K/$K.gff" ] && { echo "exists $K"; exit 0; }
[ -n "${MOD_PROKKA:-}" ] && module load "$MOD_PROKKA"
prokka --version 2>&1 || true
TAG=$(printf 'AQ%03d' "$SLURM_ARRAY_TASK_ID")
prokka --cpus "${SLURM_CPUS_PER_TASK:-8}" --kingdom Bacteria --outdir "$O/$K" --prefix "$K" \
  --locustag "$TAG" --force --quiet "$REPRO_A_WORK/genomes/$K.fa"
echo "done $K"
