#!/bin/bash
#SBATCH --job-name=eq07_val
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/07_endemicity/logs/validate_%j.out
#SBATCH --error=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/07_endemicity/logs/validate_%j.err
bash /ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/07_endemicity/scripts/validate_skani.sh
