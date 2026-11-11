#!/bin/bash
# Rebuild one genome-scale model per array task with the original gapsmith binary, database and
# command line (analyses on IBEX: 06_aquatic_scavenging/scripts/array.sbatch):
#     gapsmith --data-dir $DATA doall $FAA -f $OUT/ -A diamond
# Inputs: $C_WORK/inputs/keys.txt (one catalog key per line; line N = array task N) and
#         $C_WORK/inputs/proteins/<key>.faa.gz (the package files data/proteins/*.faa.gz).
# Submit: sbatch --array=1-211%40 01_gapsmith_rebuild.sbatch   (after `source reproduction/env.sh`)
# Optional: REBUILD_SET=<name> writes to $C_WORK/<name>/ (default rebuilt); SEQ_DIR=<dir> passes --seq-dir
# (used for the second rebuild against the gapseq-1.4.0 package sequence DB, set rebuilt_pkgseq).
#SBATCH --job-name=C_gapsmith
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --partition=batch
#SBATCH --output=logs/gs_%A_%a.out
set -uo pipefail
: "${C_WORK:?set C_WORK, see reproduction/env.example.sh}"; : "${EQ_TOOLS:?set EQ_TOOLS, see reproduction/env.example.sh}"; : "${CONDA_ROOT:?set CONDA_ROOT, see reproduction/env.example.sh}"
export TMPDIR=$C_WORK/tmp/gs_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
mkdir -p "$TMPDIR"
source "$CONDA_ROOT/etc/profile.d/conda.sh"
conda activate gapseq-env
GAPSMITH=${GAPSMITH_BIN:-$EQ_TOOLS/gapsmith/bin/gapsmith}
DATA=${GAPSMITH_DATA:-$EQ_TOOLS/gapsmith/data_merged}
KEY=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$C_WORK/inputs/keys.txt")
[ -n "$KEY" ] || { echo "no key for task $SLURM_ARRAY_TASK_ID"; exit 1; }
OD=$C_WORK/${REBUILD_SET:-rebuilt}/$KEY
mkdir -p "$OD" "$C_WORK/inputs/faa"
FAA=$C_WORK/inputs/faa/$KEY.faa
[ -s "$FAA" ] || gzip -dc "$C_WORK/inputs/proteins/$KEY.faa.gz" > "$FAA"
echo "[$(date -Iseconds)] key=$KEY host=$(hostname) faa_sha256=$(sha256sum "$FAA" | cut -c1-64)"
"$GAPSMITH" --version
which diamond; diamond version 2>&1 | head -1
start=$(date +%s)
SEQARG=(); [ -n "${SEQ_DIR:-}" ] && SEQARG=(--seq-dir "$SEQ_DIR")
"$GAPSMITH" --data-dir "$DATA" doall "$FAA" -f "$OD/" -A diamond "${SEQARG[@]}" > "$OD/$KEY.log" 2>&1
rc=$?
echo "[$(date -Iseconds)] key=$KEY rc=$rc seconds=$(( $(date +%s) - start ))"
ls -la "$OD"
tail -12 "$OD/$KEY.log"
rm -rf "$TMPDIR"
exit $rc
