#!/bin/bash
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
: "${IBEX_SCRATCH:?set IBEX_SCRATCH; see analyses-ibex/env.example.sh}"
# Stage the 211 aquatic-catalog genomes (124 WGS + 87 MAG) into a flat genomes/ dir.
# Maps each crosswalk catalog_key to its nucleotide assembly FASTA.
set -euo pipefail

BASE=${EQ_WORK_DIR}/00_crosswalk/drep_reconcile
CW=${EQ_WORK_DIR}/00_crosswalk/crosswalk.tsv
WGS_DIR=${IBEX_SCRATCH}/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/WGS_assembly_data_final/assembly_fasta
MAG_DIR=${IBEX_SCRATCH}/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/EQ_MAG_TN_updated/MAG_assembly_fasta

GDIR=$BASE/genomes
mkdir -p "$GDIR"
rm -f "$GDIR"/*.fa 2>/dev/null || true
: > "$BASE/mapping.tsv"
: > "$BASE/missing.tsv"

miss=0
n=0
# Read crosswalk: col1=catalog_key, col3=source
tail -n +2 "$CW" | while IFS=$'\t' read -r key genome source rest; do
  [ -z "$key" ] && continue
  if [ "$source" = "WGS" ]; then
    src="$WGS_DIR/${key}.fasta"
    if [ ! -f "$src" ]; then
      # known quirk: key ..._bin2_metaflye -> file ...bin2-metaflye.fasta
      alt=$(echo "$key" | sed 's/_bin2_metaflye/_bin2-metaflye/; s/_bin1_metaflye/_bin1-metaflye/')
      src="$WGS_DIR/${alt}.fasta"
    fi
  elif [ "$source" = "MAG" ]; then
    src="$MAG_DIR/${key}.fasta"
  else
    continue
  fi
  dest="$GDIR/${key}.fa"
  if [ -f "$src" ]; then
    ln -sf "$src" "$dest"
    printf '%s\t%s\t%s\n' "$key" "$source" "$src" >> "$BASE/mapping.tsv"
    n=$((n+1))
  else
    printf '%s\t%s\t%s\n' "$key" "$source" "MISSING:$src" >> "$BASE/missing.tsv"
    miss=$((miss+1))
  fi
done

echo "Staged genomes: $(ls "$GDIR"/*.fa 2>/dev/null | wc -l)"
echo "Mapping rows:   $(wc -l < "$BASE/mapping.tsv")"
echo "Missing:        $(wc -l < "$BASE/missing.tsv")"
if [ -s "$BASE/missing.tsv" ]; then
  echo "--- MISSING ---"; cat "$BASE/missing.tsv"
fi
