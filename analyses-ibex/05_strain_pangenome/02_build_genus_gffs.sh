#!/bin/bash
# Assemble per-genus GFF directories from WGS prokka outputs + freshly annotated MAG prokka outputs.
# GFFs are copied (roary mangles names internally; copy to <genome>.gff so roary labels strains by genome id).
set -euo pipefail
CW=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/00_crosswalk/crosswalk.tsv
WGS_PROK=/ibex/scratch/projects/c2014/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/WGS_assembly_data_final/prokka
MAG_PROK=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/05_strain_pangenome/mag_prokka
BASE=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/05_strain_pangenome

missing=0
while IFS=$'\t' read -r key genome src site genus; do
  GDIR="$BASE/$genus/gff"
  mkdir -p "$GDIR"
  if [ "$src" = "WGS" ]; then
    SRCGFF=$(ls "$WGS_PROK/$key/"*.gff 2>/dev/null | head -1 || true)
  else
    PREFIX=$(echo "$key" | tr '.-' '__')
    SRCGFF=$(ls "$MAG_PROK/$key/$PREFIX.gff" 2>/dev/null | head -1 || true)
  fi
  if [ -z "$SRCGFF" ] || [ ! -s "$SRCGFF" ]; then
    echo "MISSING GFF: $genus $key ($src)"; missing=$((missing+1)); continue
  fi
  # sanity: must contain ##FASTA
  if ! grep -q '##FASTA' "$SRCGFF"; then echo "NO ##FASTA: $SRCGFF"; missing=$((missing+1)); continue; fi
  cp -f "$SRCGFF" "$GDIR/$genome.gff"
done < "$BASE/target_genomes.tsv"

echo "=== per-genus GFF counts ==="
for g in Salinivibrio Halomonas Vreelandella Idiomarina Marinobacter; do
  n=$(ls "$BASE/$g/gff/"*.gff 2>/dev/null | wc -l)
  echo "$g: $n"
done
echo "missing total: $missing"
