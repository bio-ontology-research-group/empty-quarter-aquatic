#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --job-name=aquatic-output-qc
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/reproducibility/review-loop-20261012/structural-qc/mapping-check/slurm-%j.out
set -euo pipefail
python3 /ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/reproducibility/review-loop-20261012/structural-qc/mapping-check/structural_output_qc.py --input /ibex/scratch/projects/c2014/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/analysis_result --output /ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/reproducibility/review-loop-20261012/structural-qc/mapping-check
