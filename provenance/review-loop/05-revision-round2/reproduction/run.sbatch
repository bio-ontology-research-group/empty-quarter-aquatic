#!/bin/bash
#SBATCH --partition=batch
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --job-name=aquatic-trait-qc
#SBATCH --output=logs/slurm-%j.out
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
set -euo pipefail
module load R/4.5.0/gnu-12.2.0
Rscript ${EQ_WORK_DIR}/reproducibility/review-loop-20261012/trait-diagnostic/fit_traits.R ${EQ_WORK_DIR}/reproducibility/review-loop-20261012/trait-diagnostic
