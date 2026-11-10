#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --partition=debug
#SBATCH --job-name=roary_val_Halomonas
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/05_strain_pangenome/logs/roary_val_%j.out
#SBATCH --error=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/05_strain_pangenome/logs/roary_val_%j.err

set -euo pipefail
module load roary/3.13.0 mafft/7.505-with-extensions
BASE=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/05_strain_pangenome
R=$BASE/scripts

# Halomonas is all WGS (9 genomes, prokka GFFs exist) -> validate full GFF-build + roary path now.
bash $R/02_build_genus_gffs.sh || true   # builds all available genus GFF dirs; Halomonas fully ready

GDIR=$BASE/Halomonas/gff
OUT=$BASE/Halomonas/roary
rm -rf "$OUT"
roary -e --mafft -p 16 -i 95 -cd 95 -f "$OUT" "$GDIR"/*.gff

echo "=== roary summary ==="
cat "$OUT/summary_statistics.txt" 2>/dev/null || true
echo "=== gene_presence_absence head ==="
head -2 "$OUT/gene_presence_absence.csv" 2>/dev/null | cut -c1-160
echo "DONE validation Halomonas"
