#!/bin/bash
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
: "${IBEX_SCRATCH:?set IBEX_SCRATCH; see analyses-ibex/env.example.sh}"
# Build a manifest mapping each of the 211 aquatic genomes -> nucleotide assembly fasta.
set -euo pipefail
BASE=${EQ_WORK_DIR}/04_plasmid_hgt
CW=${EQ_WORK_DIR}/00_crosswalk/crosswalk.tsv
WGS_DIR=${IBEX_SCRATCH}/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/WGS_assembly_data_final/assembly_fasta
MAG_DIR=${IBEX_SCRATCH}/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/EQ_MAG_TN_updated/MAG_assembly_fasta
mkdir -p "$BASE"
MAN="$BASE/manifest.tsv"
MISS="$BASE/manifest_missing.tsv"
: > "$MAN"
: > "$MISS"
# cols: catalog_key genome source site nuc_fasta
tail -n +2 "$CW" | while IFS=$'\t' read -r key genome source site rest; do
  if [ "$source" = "WGS" ]; then
    f="$WGS_DIR/${key}.fasta"
  else
    f="$MAG_DIR/${key}.fasta"
  fi
  if [ -f "$f" ]; then
    printf '%s\t%s\t%s\t%s\t%s\n' "$key" "$genome" "$source" "$site" "$f" >> "$MAN"
  else
    printf '%s\t%s\t%s\t%s\t%s\n' "$key" "$genome" "$source" "$site" "MISSING:$f" >> "$MISS"
  fi
done
echo "Manifest rows: $(wc -l < "$MAN")"
echo "Missing rows: $(wc -l < "$MISS")"
if [ -s "$MISS" ]; then echo '--- MISSING ---'; cat "$MISS"; fi
