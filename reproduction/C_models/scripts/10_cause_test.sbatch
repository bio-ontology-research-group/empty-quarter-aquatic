#!/bin/bash
# Cause of model non-identity. Five genomes, original binary/data/command, three conditions:
#   task 1  noplaceholder : --seq-dir = copy of the sequence DB without the 46 empty placeholder files
#                           (size 0, mtime >= 2026-06-24) written after the original run (2026-06-16)
#   task 2  t1_rep1       : current sequence DB, -K 1 (single thread)
#   task 3  t1_rep2       : identical repeat of task 2
#   task 4  pkgseq        : --seq-dir = the sequence DB shipped in the bioconda gapseq-1.4.0 package
#                           (pkgs/gapseq-1.4.0-h9ee0642_1/share/gapseq/dat/seq, files dated 2024-11), i.e. the
#                           DB state before the 2026-06-24 sequence update (whose tar extraction kept the
#                           release mtimes of 2026-05-27/28, so the update is not visible as newer files)
# (09_gapsmith_repeat.sbatch covers repeats at the default 8 threads.)
# Submit: sbatch --array=1-4 10_cause_test.sbatch
#SBATCH --job-name=C_cause
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --partition=batch
#SBATCH --output=logs/cause_%A_%a.out
set -uo pipefail
: "${C_WORK:?set C_WORK, see reproduction/env.example.sh}"; : "${EQ_TOOLS:?set EQ_TOOLS, see reproduction/env.example.sh}"; : "${CONDA_ROOT:?set CONDA_ROOT, see reproduction/env.example.sh}"
source "$CONDA_ROOT/etc/profile.d/conda.sh"; conda activate gapseq-env
GAPSMITH=${GAPSMITH_BIN:-$EQ_TOOLS/gapsmith/bin/gapsmith}; DATA=${GAPSMITH_DATA:-$EQ_TOOLS/gapsmith/data_merged}
KEYS=(01_MR59-3 19_MR59-1 41_MR60-2 FLYE-MaxBin2-60-BF1.002 METAMDBG-MaxBin2-60-BF1.006)
case $SLURM_ARRAY_TASK_ID in
  1) COND=noplaceholder; SEQ=$C_WORK/db/seq_noplaceholder; EXTRA=()
     if [ ! -f "$SEQ/.done" ]; then
       rm -rf "$SEQ"; mkdir -p "$SEQ"; cp -rL "$DATA/seq/." "$SEQ/"
       find -L "$DATA/seq" -type f -size 0 -newermt 2026-06-24 -printf '%P\n' | sort > "$C_WORK/db/placeholders_removed.txt"
       while read -r p; do rm -f "$SEQ/$p"; done < "$C_WORK/db/placeholders_removed.txt"
       echo "removed $(wc -l < "$C_WORK/db/placeholders_removed.txt") placeholder files"; touch "$SEQ/.done"
     fi
     SEQARG=(--seq-dir "$SEQ");;
  2) COND=t1_rep1; SEQARG=(); EXTRA=(-K 1);;
  3) COND=t1_rep2; SEQARG=(); EXTRA=(-K 1);;
  4) COND=pkgseq; SEQARG=(--seq-dir "${PKG_SEQ_DIR:?set PKG_SEQ_DIR, see reproduction/env.example.sh}"); EXTRA=();;
esac
for KEY in "${KEYS[@]}"; do
  OD=$C_WORK/cause/$COND/$KEY; rm -rf "$OD"; mkdir -p "$OD"
  export TMPDIR=$C_WORK/tmp/cause_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}; mkdir -p "$TMPDIR"
  "$GAPSMITH" --data-dir "$DATA" doall "$C_WORK/inputs/faa/$KEY.faa" -f "$OD/" -A diamond "${SEQARG[@]}" "${EXTRA[@]}" > "$OD/$KEY.log" 2>&1
  echo "$COND $KEY rc=$? rxn=$(sort "$OD/$KEY-all-Reactions.tbl" | sha256sum | cut -c1-16) filled=$(sha256sum "$OD/$KEY-filled.xml" | cut -c1-16)"
  rm -rf "$TMPDIR"
done
