#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --job-name=aq_phystat
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/12_phylo_trait/scripts/phystat_%j.log
set -euo pipefail
module load R/4.5.0/gnu-12.2.0
Rscript /ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/12_phylo_trait/scripts/phylo_stats2.R
echo STATS_DONE
