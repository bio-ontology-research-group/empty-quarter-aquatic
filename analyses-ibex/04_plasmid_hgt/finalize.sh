#!/bin/bash
: "${CONDA_ROOT:?set CONDA_ROOT; see analyses-ibex/env.example.sh}"
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
# Wait for the geNomad array to drain, then run the target-gene/contig intersection
# and print a Site-60-prioritized summary. Safe to re-run.
set -uo pipefail
BASE=${EQ_WORK_DIR}/04_plasmid_hgt
JOB=${1:-47744785}

while squeue -u "$USER" -j "$JOB" -h 2>/dev/null | grep -q .; do
  sleep 60
done
echo "[finalize] array $JOB drained"

# Report any failed array tasks.
sacct -j "$JOB" --format=JobID,State,ExitCode -n 2>/dev/null | grep -vE 'COMPLETED|\.batch|\.extern' | grep -v '^$' || true

DONE=$(ls "$BASE"/genomad_out/*/*_summary/*_plasmid_summary.tsv 2>/dev/null | wc -l)
echo "[finalize] genomes with geNomad summary: $DONE / 211"

source ${CONDA_ROOT}/etc/profile.d/conda.sh
conda activate genomad-env
cd "$BASE"
python intersect_targets.py

echo "=================== SITE-60 TARGET GENES ==================="
awk -F'\t' 'NR==1 || $4=="S60"' "$BASE/target_gene_contig_class.tsv" \
  | cut -f1,4,5,7,8,9,10,14 | column -t -s$'\t'
echo "=================== PLASMID-BORNE TARGETS (any site) ==================="
awk -F'\t' 'NR==1 || $8=="plasmid" || $8=="virus"' "$BASE/target_gene_contig_class.tsv" \
  | cut -f1,4,5,7,8,9,10,14 | column -t -s$'\t'
