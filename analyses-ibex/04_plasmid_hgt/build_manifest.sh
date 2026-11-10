#!/bin/bash
# Build a manifest mapping each of the 211 aquatic genomes -> nucleotide assembly fasta.
set -euo pipefail
BASE=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/04_plasmid_hgt
CW=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/00_crosswalk/crosswalk.tsv
WGS_DIR=/ibex/scratch/projects/c2014/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/WGS_assembly_data_final/assembly_fasta
MAG_DIR=/ibex/scratch/projects/c2014/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/EQ_MAG_TN_updated/MAG_assembly_fasta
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
