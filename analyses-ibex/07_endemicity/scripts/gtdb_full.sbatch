#!/bin/bash
#SBATCH --job-name=eq07_gtdb
#SBATCH --partition=batch
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --output=logs/gtdb_full_%j.out
#SBATCH --error=logs/gtdb_full_%j.err
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
set -e
WD=${EQ_WORK_DIR}/07_endemicity
echo "=== STAGE 1a: sketch GTDB r226 ==="; date
bash $WD/scripts/sketch_gtdb.sh
echo "=== STAGE 1b: search 211 EQ genomes vs DB ==="; date
bash $WD/scripts/search_gtdb.sh
echo "=== STAGE 2: classify ==="; date
python3 $WD/scripts/classify_endemicity.py
echo "=== DONE ==="; date
