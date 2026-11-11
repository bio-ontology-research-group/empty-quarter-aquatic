#!/bin/bash
#SBATCH --partition=batch
#SBATCH --job-name=aq_phystat
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=logs/phystat_%j.log
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
set -euo pipefail
module load R/4.5.0/gnu-12.2.0
Rscript ${EQ_WORK_DIR}/12_phylo_trait/scripts/phylo_stats2.R
echo STATS_DONE
