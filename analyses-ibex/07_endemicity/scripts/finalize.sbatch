#!/bin/bash
#SBATCH --job-name=eq07_fin
#SBATCH --partition=batch
#SBATCH --time=00:15:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=logs/finalize_%j.out
#SBATCH --error=logs/finalize_%j.err
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
WD=${EQ_WORK_DIR}/07_endemicity
module load gtdb-tk/2.5.2 2>/dev/null || true
echo "=== combined classify (GTDB + GEM if present) ==="
python3 $WD/scripts/classify_combined.py
echo "=== plot ==="
python3 $WD/scripts/plot_endemicity.py 2>&1 | tail -3
echo DONE
