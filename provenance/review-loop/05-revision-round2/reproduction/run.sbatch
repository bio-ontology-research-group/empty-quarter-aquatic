#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --job-name=aquatic-trait-qc
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/reproducibility/review-loop-20261012/trait-diagnostic/slurm-%j.out
set -euo pipefail
module load R/4.5.0/gnu-12.2.0
Rscript /ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/reproducibility/review-loop-20261012/trait-diagnostic/fit_traits.R /ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/reproducibility/review-loop-20261012/trait-diagnostic
