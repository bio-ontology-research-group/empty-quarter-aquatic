#!/bin/bash
#SBATCH --job-name=eq07_gtdb
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/07_endemicity/logs/gtdb_full_%j.out
#SBATCH --error=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/07_endemicity/logs/gtdb_full_%j.err
set -e
WD=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/07_endemicity
echo "=== STAGE 1a: sketch GTDB r226 ==="; date
bash $WD/scripts/sketch_gtdb.sh
echo "=== STAGE 1b: search 211 EQ genomes vs DB ==="; date
bash $WD/scripts/search_gtdb.sh
echo "=== STAGE 2: classify ==="; date
python3 $WD/scripts/classify_endemicity.py
echo "=== DONE ==="; date
