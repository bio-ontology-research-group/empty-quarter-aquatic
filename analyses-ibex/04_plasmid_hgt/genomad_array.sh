#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --job-name=genomad_aq
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/04_plasmid_hgt/logs/genomad_%A_%a.out
#SBATCH --error=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/04_plasmid_hgt/logs/genomad_%A_%a.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
set -euo pipefail

BASE=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/04_plasmid_hgt
MAN=$BASE/manifest.tsv
DB=/ibex/scratch/projects/c2014/rob/metagenomics/06_phage/db/genomad_db
OUTROOT=$BASE/genomad_out
mkdir -p "$OUTROOT" "$BASE/logs"

source /ibex/scratch/projects/c2014/rob/miniconda3/etc/profile.d/conda.sh
conda activate genomad-env

# Pick the manifest row for this array task (1-based).
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$MAN")
KEY=$(echo "$LINE" | cut -f1)
GENOME=$(echo "$LINE" | cut -f2)
FASTA=$(echo "$LINE" | cut -f5)

OUTDIR=$OUTROOT/$KEY
# Skip if a previous run already finished (summary dir present).
if ls "$OUTDIR"/*_summary/*_plasmid_summary.tsv >/dev/null 2>&1; then
  echo "[skip] $KEY already complete"
  exit 0
fi
mkdir -p "$OUTDIR"

echo "[run] task=$SLURM_ARRAY_TASK_ID key=$KEY genome=$GENOME fasta=$FASTA"
genomad end-to-end --cleanup --threads "${SLURM_CPUS_PER_TASK}" \
  "$FASTA" "$OUTDIR" "$DB"
echo "[done] $KEY"
