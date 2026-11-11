#!/bin/bash
#SBATCH --partition=batch
#SBATCH --job-name=smetana_env
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=logs/build_env_%j.out
#SBATCH --error=logs/build_env_%j.err
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
bash ${EQ_WORK_DIR}/09_metabolic_complementarity/setup_env.sh
