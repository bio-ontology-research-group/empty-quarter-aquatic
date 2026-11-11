#!/bin/bash
#SBATCH --job-name=reproA_gtdbtk
#SBATCH --partition=batch
#SBATCH --time=16:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=200G
# GTDB-Tk 2.5.2 classify_wf against GTDB release 226 (Methods). The mash ANI pre-screen is
# skipped, so every genome is placed in the reference tree and then assigned by skani ANI
# within the species radius (the classification rule is the same as with the pre-screen).
set -euo pipefail
: "${REPRO_A_WORK:?set REPRO_A_WORK, see reproduction/env.example.sh}"; : "${GTDBTK_DATA_PATH:?set GTDBTK_DATA_PATH, see reproduction/env.example.sh}"
WANT_DB=$GTDBTK_DATA_PATH
[ -n "${MOD_GTDBTK:-}" ] && module load "$MOD_GTDBTK"
export GTDBTK_DATA_PATH=$WANT_DB   # the module prepends its own path; force the requested release
BIGTMP=$REPRO_A_WORK/tmp_gtdbtk; mkdir -p "$BIGTMP"
# Python multiprocessing puts AF_UNIX sockets in TMPDIR; the work path exceeds the 107-byte socket
# limit, so TMPDIR points to a short per-job directory (SHORT_TMP_ROOT, default $HOME/.rtmp).
# The tools also pass --tmpdir to Python's tempfile, so the short path is a symlink to the work-dir
# scratch area: sockets get a short path, data still lands on scratch.
mkdir -p "${SHORT_TMP_ROOT:-$HOME/.rtmp}"
export TMPDIR=${SHORT_TMP_ROOT:-$HOME/.rtmp}/g${SLURM_JOB_ID:-$$}; ln -sfn "$BIGTMP" "$TMPDIR"; trap 'rm -f "$TMPDIR"' EXIT
gtdbtk --version
cat "$GTDBTK_DATA_PATH/metadata/metadata.txt" 2>/dev/null || true
gtdbtk classify_wf --genome_dir "$REPRO_A_WORK/genomes" -x fa --out_dir "$REPRO_A_WORK/gtdbtk" \
  --cpus "${SLURM_CPUS_PER_TASK:-32}" --pplacer_cpus 8 --skip_ani_screen --tmpdir "$TMPDIR"
for f in "$REPRO_A_WORK"/gtdbtk/gtdbtk.*.summary.tsv; do
  cp "$f" "$REPRO_A_WORK/tables/$(basename "$f")"; done
echo GTDBTK_DONE
