#!/bin/bash
#SBATCH --job-name=eq07_val
#SBATCH --partition=batch
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=logs/validate_%j.out
#SBATCH --error=logs/validate_%j.err
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
bash ${EQ_WORK_DIR}/07_endemicity/scripts/validate_skani.sh
