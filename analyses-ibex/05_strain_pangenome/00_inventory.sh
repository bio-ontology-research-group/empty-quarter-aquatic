#!/bin/bash
# Inventory: for each target-genus genome, check prokka GFF and assembly fasta availability.
set -euo pipefail
CW=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/00_crosswalk/crosswalk.tsv
PROK=/ibex/scratch/projects/c2014/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/WGS_assembly_data_final/prokka
WFA=/ibex/scratch/projects/c2014/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/WGS_assembly_data_final/assembly_fasta
MFA=/ibex/scratch/projects/c2014/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/EQ_MAG_TN_updated/MAG_assembly_fasta
OUT=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/05_strain_pangenome
mkdir -p "$OUT"

awk -F'\t' 'NR>1 && ($7 ~ /^Salinivibrio/||$7 ~ /^Halomonas/||$7 ~ /^Vreelandella/||$7 ~ /^Idiomarina/||$7 ~ /^Marinobacter/){
  g=$7; sub(/ .*/,"",g); print $1"\t"$2"\t"$3"\t"$4"\t"g
}' "$CW" > "$OUT/target_genomes.tsv"

printf "key\tgenome\tsrc\tsite\tgenus\tprokka_gff\tfasta\n" > "$OUT/inventory.tsv"
while IFS=$'\t' read -r key genome src site genus; do
  gff=$(ls "$PROK/$key/"*.gff 2>/dev/null | head -1 || true)
  pflag="MISSING"; [ -n "$gff" ] && pflag="$gff"
  faflag="MISSING"
  [ -f "$WFA/$key.fasta" ] && faflag="$WFA/$key.fasta"
  [ -f "$MFA/$key.fasta" ] && faflag="$MFA/$key.fasta"
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$key" "$genome" "$src" "$site" "$genus" "$pflag" "$faflag" >> "$OUT/inventory.tsv"
done < "$OUT/target_genomes.tsv"

echo "=== prokka availability by genus/source ==="
awk -F'\t' 'NR>1{p=($6=="MISSING"?"noGFF":"GFF"); f=($7=="MISSING"?"noFA":"FA"); print $5"\t"$3"\t"p"\t"f}' "$OUT/inventory.tsv" | sort | uniq -c
echo "=== total per genus ==="
awk -F'\t' 'NR>1{print $5}' "$OUT/inventory.tsv" | sort | uniq -c
echo "=== genomes missing GFF ==="
awk -F'\t' 'NR>1 && $6=="MISSING"{print $1"\t"$3"\t"$5"\tfasta="$7}' "$OUT/inventory.tsv"
