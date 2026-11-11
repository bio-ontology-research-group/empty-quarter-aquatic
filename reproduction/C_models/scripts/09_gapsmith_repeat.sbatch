#!/bin/bash
# Determinism test: rebuild the same genomes three more times with identical inputs and compare.
#SBATCH --job-name=C_gs_repeat
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --partition=batch
#SBATCH --output=logs/gs_repeat_%A_%a.out
set -uo pipefail
: "${C_WORK:?set C_WORK, see reproduction/env.example.sh}"; : "${EQ_TOOLS:?set EQ_TOOLS, see reproduction/env.example.sh}"; : "${CONDA_ROOT:?set CONDA_ROOT, see reproduction/env.example.sh}"
source "$CONDA_ROOT/etc/profile.d/conda.sh"; conda activate gapseq-env
GAPSMITH=${GAPSMITH_BIN:-$EQ_TOOLS/gapsmith/bin/gapsmith}; DATA=${GAPSMITH_DATA:-$EQ_TOOLS/gapsmith/data_merged}
KEYS=(01_MR59-3 41_MR60-2 FLYE-MaxBin2-60-BF1.002)
for KEY in "${KEYS[@]}"; do
  R=$SLURM_ARRAY_TASK_ID
  OD=$C_WORK/repeat/rep$R/$KEY; mkdir -p "$OD"
  export TMPDIR=$C_WORK/tmp/rep_${SLURM_ARRAY_JOB_ID}_${R}; mkdir -p "$TMPDIR"
  "$GAPSMITH" --data-dir "$DATA" doall "$C_WORK/inputs/faa/$KEY.faa" -f "$OD/" -A diamond > "$OD/$KEY.log" 2>&1
  echo "rep$R $KEY rc=$? $(sha256sum "$OD/$KEY-all-Reactions.tbl" | cut -c1-16) $(sha256sum "$OD/$KEY-filled.xml" | cut -c1-16)"
  rm -rf "$TMPDIR"
done
