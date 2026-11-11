#!/bin/bash
# Re-cluster the catalogue proteomes as described in Text S2 (MMseqs2 13.4, set-cover mode,
# >=90% identity, >=80% bidirectional coverage), separately for the 124 isolates and the 87 MAGs
# of the package (data/proteins), and count representatives.
#SBATCH --job-name=C_mmseqs
#SBATCH --partition=batch
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=logs/mmseqs_%j.out
set -euo pipefail
: "${C_WORK:?set C_WORK, see reproduction/env.example.sh}"
module load ${MMSEQS_MODULE:-mmseqs2/13.4}
mmseqs version
O=$C_WORK/struct/cluster
mkdir -p "$O"
export TMPDIR=$C_WORK/tmp/mmseqs_$SLURM_JOB_ID; mkdir -p "$TMPDIR"
for T in WGS MAG; do
  : > "$O/$T.faa"
  awk -F'\t' -v t=$T 'NR>1 && $3==t {print $1}' "$C_WORK/inputs/genome_files.tsv" | while read k; do
    gzip -dc "$C_WORK/inputs/proteins/$k.faa.gz" | awk -v k="$k" '/^>/{split($1,a,">"); print ">" k "|" a[2]; next}{print}' >> "$O/$T.faa"
  done
  echo "$T genomes: $(awk -F'\t' -v t=$T 'NR>1 && $3==t' "$C_WORK/inputs/genome_files.tsv" | wc -l) proteins: $(grep -c '>' "$O/$T.faa")"
  mmseqs easy-cluster "$O/$T.faa" "$O/$T" "$TMPDIR/$T" --min-seq-id 0.9 -c 0.8 --cov-mode 0 --cluster-mode 0 --threads 16 > "$O/$T.log" 2>&1
  echo "$T representatives: $(grep -c '>' "$O/${T}_rep_seq.fasta")"
done
rm -rf "$TMPDIR" "$O"/*_all_seqs.fasta
