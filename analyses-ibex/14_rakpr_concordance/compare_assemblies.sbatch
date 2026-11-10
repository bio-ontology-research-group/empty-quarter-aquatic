#!/bin/bash
#SBATCH --job-name=aqcmp
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=%x-%j.out
W=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/reproducibility/package-20261110
cd $W
python3 cmp.py $W
