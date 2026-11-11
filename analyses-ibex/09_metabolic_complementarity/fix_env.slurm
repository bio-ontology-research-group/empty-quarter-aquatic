#!/bin/bash
#SBATCH --partition=batch
#SBATCH --job-name=smetana_fixenv
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=logs/fix_env_%j.out
#SBATCH --error=logs/fix_env_%j.err
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
bash ${EQ_WORK_DIR}/09_metabolic_complementarity/fix_env.sh
