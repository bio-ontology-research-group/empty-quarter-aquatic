#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --job-name=roary
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/05_strain_pangenome/logs/roary_%x_%j.out
#SBATCH --error=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/05_strain_pangenome/logs/roary_%x_%j.err

# Usage: sbatch --job-name=roary_<genus> 03_roary.sbatch <genus>
set -euo pipefail
module load roary/3.13.0 mafft/7.505-with-extensions

GENUS=$1
BASE=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/05_strain_pangenome
GDIR="$BASE/$GENUS/gff"
OUT="$BASE/$GENUS/roary"
rm -rf "$OUT"

# -e --mafft: core gene alignment; -p threads; -i 95 default blastp identity; -cd 95 core definition
roary -e --mafft -p 16 -i 95 -cd 95 -f "$OUT" "$GDIR"/*.gff

echo "DONE roary $GENUS -> $OUT/gene_presence_absence.csv"
