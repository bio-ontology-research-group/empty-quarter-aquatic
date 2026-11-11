#!/bin/bash
# Determinism test of SMETANA detailed mode on the shipped models, ten-genome focal community.
# Task 1 and 2: PYTHONHASHSEED=0 (identical repeats); task 3: PYTHONHASHSEED=1; task 4: unset (as originally).
#   sbatch --array=1-4 04c_smetana_determinism.sbatch
#SBATCH --job-name=C_smdet
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
#SBATCH --partition=batch
#SBATCH --output=logs/smdet_%A_%a.out
set -euo pipefail
: "${C_WORK:?set C_WORK, see reproduction/env.example.sh}"; : "${EQ_SMETANA_ENV:?set EQ_SMETANA_ENV, see reproduction/env.example.sh}"
export PATH=$EQ_SMETANA_ENV/bin:$PATH TMPDIR=$C_WORK/tmp
C=$C_WORK/rerun/smd_orig_communities/focal_s60_DoL_genera.tsv   # copy of rerun/smetana_orig/communities/focal_s60_DoL_genera.tsv (04_smetana_rerun.sbatch orig)
O=$C_WORK/rerun/smdet; mkdir -p "$O"
case $SLURM_ARRAY_TASK_ID in 1) export PYTHONHASHSEED=0; T=seed0_a;; 2) export PYTHONHASHSEED=0; T=seed0_b;;
  3) export PYTHONHASHSEED=1; T=seed1;; 4) unset PYTHONHASHSEED; T=unset;; esac
mapfile -t M < <(grep -v '^$' "$C")
smetana --flavor fbc2 -o "$O/$T" --solver scip -d "${M[@]}"
sha256sum "$O/${T}_detailed.tsv"
