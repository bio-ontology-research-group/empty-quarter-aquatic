#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --job-name=mro_recover
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/09_metabolic_complementarity/logs/recover_mro_%j.out
#SBATCH --error=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/09_metabolic_complementarity/logs/recover_mro_%j.err
set -e
ROOT=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/09_metabolic_complementarity
MAMBA=$ROOT/micromamba/envs/metabolism
export PATH=$MAMBA/bin:$PATH
cd $ROOT
$MAMBA/bin/python recover_mro.py
echo "=== recovered outputs ==="
for f in $ROOT/results/*_global_mro.tsv $ROOT/results/*_global_sub25.tsv; do [ -f "$f" ] && echo "$f:" && cat "$f"; done
