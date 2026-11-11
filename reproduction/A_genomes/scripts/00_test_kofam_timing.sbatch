#!/bin/bash
#SBATCH --job-name=reproA_kofamtest
#SBATCH --partition=debug
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
# Timing test of KofamScan on one package protein set (data/proteins/<key>.faa.gz) before the array.
set -euo pipefail
: "${REPRO_A_WORK:?set REPRO_A_WORK, see reproduction/env.example.sh}"
K=${1:-19_MR59-1}
[ -n "${MOD_KOFAMSCAN:-}" ] && module load "$MOD_KOFAMSCAN"
[ -n "${MOD_HMMER:-}" ] && module load "$MOD_HMMER"
T=$REPRO_A_WORK/tmp_kofamtest; rm -rf "$T"; mkdir -p "$T" "$REPRO_A_WORK/kofam_test"
gzip -dc "${PROTEIN_DIR:-$PKG_ROOT/data/proteins}/$K.faa.gz" > "$T/$K.faa"
exec_annotation --version 2>&1 || true
hmmsearch -h | sed -n 2p
time exec_annotation -o "$REPRO_A_WORK/kofam_test/$K.kofam.tsv" -p "$KOFAM_PROFILE_DIR/prokaryote.hal" \
  -k "$KOFAM_KO_LIST" --cpu "${SLURM_CPUS_PER_TASK:-8}" --tmp-dir "$T/tmp" -f detail-tsv "$T/$K.faa"
grep -c '^\*' "$REPRO_A_WORK/kofam_test/$K.kofam.tsv" || true
rm -rf "$T"
