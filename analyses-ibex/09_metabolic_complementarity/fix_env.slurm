#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --job-name=smetana_fixenv
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/09_metabolic_complementarity/logs/fix_env_%j.out
#SBATCH --error=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/09_metabolic_complementarity/logs/fix_env_%j.err
bash /ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/09_metabolic_complementarity/fix_env.sh
