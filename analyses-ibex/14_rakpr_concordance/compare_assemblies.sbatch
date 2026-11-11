#!/bin/bash
#SBATCH --job-name=aqcmp
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=%x-%j.out
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
W=${EQ_WORK_DIR}/reproducibility/package-20261110
cd $W
python3 cmp.py $W
