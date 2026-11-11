#!/bin/bash
#SBATCH --job-name=reproA_checkm2
#SBATCH --partition=batch
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
# CheckM2 1.1.0 on all 211 assemblies (as in Methods: v1.1.0 for catalogue-wide scoring and dRep input).
set -euo pipefail
: "${REPRO_A_WORK:?set REPRO_A_WORK, see reproduction/env.example.sh}"; : "${CONDA_ROOT:?set CONDA_ROOT, see reproduction/env.example.sh}"; : "${CHECKM2DB:?set CHECKM2DB, see reproduction/env.example.sh}"
source "$CONDA_ROOT/etc/profile.d/conda.sh"
conda activate checkm2
checkm2 --version
BIGTMP=$REPRO_A_WORK/tmp_checkm2; mkdir -p "$BIGTMP"
# Python multiprocessing puts AF_UNIX sockets in TMPDIR; the work path exceeds the 107-byte socket
# limit, so TMPDIR points to a short per-job directory (SHORT_TMP_ROOT, default $HOME/.rtmp).
# The tools also pass --tmpdir to Python's tempfile, so the short path is a symlink to the work-dir
# scratch area: sockets get a short path, data still lands on scratch.
mkdir -p "${SHORT_TMP_ROOT:-$HOME/.rtmp}"
export TMPDIR=${SHORT_TMP_ROOT:-$HOME/.rtmp}/c${SLURM_JOB_ID:-$$}; ln -sfn "$BIGTMP" "$TMPDIR"; trap 'rm -f "$TMPDIR"' EXIT
checkm2 predict --threads "${SLURM_CPUS_PER_TASK:-32}" --input "$REPRO_A_WORK/genomes" -x fa \
  --output-directory "$REPRO_A_WORK/checkm2" --database_path "$CHECKM2DB" --force --tmpdir "$TMPDIR"
cp "$REPRO_A_WORK/checkm2/quality_report.tsv" "$REPRO_A_WORK/tables/checkm2_quality_report.tsv"
echo CHECKM2_DONE; wc -l "$REPRO_A_WORK/tables/checkm2_quality_report.tsv"
