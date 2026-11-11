#!/bin/bash
#SBATCH --partition=batch
#SBATCH --job-name=mro_recover
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=logs/recover_mro_%j.out
#SBATCH --error=logs/recover_mro_%j.err
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
set -e
ROOT=${EQ_WORK_DIR}/09_metabolic_complementarity
MAMBA=$ROOT/micromamba/envs/metabolism
export PATH=$MAMBA/bin:$PATH
cd $ROOT
$MAMBA/bin/python recover_mro.py
echo "=== recovered outputs ==="
for f in $ROOT/results/*_global_mro.tsv $ROOT/results/*_global_sub25.tsv; do [ -f "$f" ] && echo "$f:" && cat "$f"; done
