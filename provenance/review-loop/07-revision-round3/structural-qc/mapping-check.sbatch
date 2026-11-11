#!/bin/bash
#SBATCH --partition=batch
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --job-name=aquatic-output-qc
#SBATCH --output=logs/slurm-%j.out
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
: "${IBEX_SCRATCH:?set IBEX_SCRATCH; see analyses-ibex/env.example.sh}"
set -euo pipefail
python3 ${EQ_WORK_DIR}/reproducibility/review-loop-20261012/structural-qc/mapping-check/structural_output_qc.py --input ${IBEX_SCRATCH}/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/analysis_result --output ${EQ_WORK_DIR}/reproducibility/review-loop-20261012/structural-qc/mapping-check
