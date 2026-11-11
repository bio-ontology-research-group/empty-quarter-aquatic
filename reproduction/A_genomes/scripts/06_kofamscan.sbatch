#!/bin/bash
#SBATCH --job-name=reproA_kofam
#SBATCH --partition=batch
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --array=1-211%50
# KofamScan (exec_annotation, Methods: v1.0a) over all prokaryote KO profiles with the adaptive
# ko_list thresholds, on the Prodigal proteins of 05_genes_markers. Output: detail-tsv; hits marked
# "*" are above the KO-specific threshold.
set -euo pipefail
: "${REPRO_A_WORK:?set REPRO_A_WORK, see reproduction/env.example.sh}"; : "${KOFAM_PROFILE_DIR:?set KOFAM_PROFILE_DIR, see reproduction/env.example.sh}"; : "${KOFAM_KO_LIST:?set KOFAM_KO_LIST, see reproduction/env.example.sh}"
K=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$REPRO_A_WORK/keys.txt")
O=$REPRO_A_WORK/kofam; mkdir -p "$O"
[ -s "$O/$K.kofam.tsv.gz" ] && { echo "exists $K"; exit 0; }
[ -n "${MOD_KOFAMSCAN:-}" ] && module load "$MOD_KOFAMSCAN"
[ -n "${MOD_HMMER:-}" ] && module load "$MOD_HMMER"
T=$REPRO_A_WORK/tmp_kofam/$K; rm -rf "$T"; mkdir -p "$T"
exec_annotation -o "$O/$K.kofam.tsv" -p "$KOFAM_PROFILE_DIR/prokaryote.hal" -k "$KOFAM_KO_LIST" \
  --cpu "${SLURM_CPUS_PER_TASK:-8}" --tmp-dir "$T" -f detail-tsv "$REPRO_A_WORK/genes/faa/$K.faa"
gzip -f "$O/$K.kofam.tsv"
rm -rf "$T"
echo "done $K"
