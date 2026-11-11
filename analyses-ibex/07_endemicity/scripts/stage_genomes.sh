#!/bin/bash
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
: "${IBEX_SCRATCH:?set IBEX_SCRATCH; see analyses-ibex/env.example.sh}"
# Resolve each of the 211 catalog_keys to its assembly FASTA and symlink into genomes/.
set -euo pipefail
WD=${EQ_WORK_DIR}/07_endemicity
WGS=${IBEX_SCRATCH}/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/WGS_assembly_data_final/assembly_fasta
MAG=${IBEX_SCRATCH}/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/EQ_MAG_TN_updated/MAG_assembly_fasta
G=$WD/genomes
mkdir -p $G
rm -f $G/*.fasta 2>/dev/null || true
> $WD/scripts/query_paths.txt
> $WD/scripts/missing.txt
n=0; miss=0
while IFS=$'\t' read -r key genome source site; do
  [ -z "$key" ] && continue
  if [ "$source" = "WGS" ]; then dir=$WGS; else dir=$MAG; fi
  src="$dir/$key.fasta"
  if [ ! -f "$src" ]; then
    # try without leading numeric prefix or with .fa
    if [ -f "$dir/$key.fa" ]; then src="$dir/$key.fa"; else
      echo -e "$key\t$source\t$site\tMISSING" >> $WD/scripts/missing.txt; miss=$((miss+1)); continue
    fi
  fi
  ln -sf "$src" "$G/${key}.fasta"
  echo "$G/${key}.fasta" >> $WD/scripts/query_paths.txt
  n=$((n+1))
done < $WD/scripts/genomes_211.tsv
echo "staged=$n missing=$miss"
wc -l $WD/scripts/query_paths.txt
[ -s $WD/scripts/missing.txt ] && { echo "MISSING:"; cat $WD/scripts/missing.txt; } || echo "no missing"
