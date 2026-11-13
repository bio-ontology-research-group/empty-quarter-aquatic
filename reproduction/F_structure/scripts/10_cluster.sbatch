#!/bin/bash
# Cluster the catalogue proteomes at 90% identity (isolates and MAGs separately), split the
# representatives into chunks, and search them against UniProtKB/Swiss-Prot.
#SBATCH --job-name=aqF_cluster
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --time=06:00:00
#SBATCH --output=logs/cluster_%j.out
set -euo pipefail
: "${AQ_ROOT:?set AQ_ROOT, see reproduction/env.example.sh}"; : "${AQ_WORK:?set AQ_WORK, see reproduction/env.example.sh}"
module load singularity
IMG=$AQ_ROOT/sw/images; SX="singularity exec -B $AQ_ROOT,$AQ_WORK"
T=${SLURM_CPUS_ON_NODE:-96}; CH=${CHUNK_SIZE:-4000}
O=$AQ_WORK/F_structure; mkdir -p "$O/cluster" "$O/chunks" "$O/tmp" "$O/sprot"; cd "$O"
for S in WGS MAG; do
  if [ ! -s cluster/${S}_rep_seq.fasta ]; then
    : > cluster/$S.faa
    awk -F'\t' -v t=$S 'NR>1 && $3==t {print $1}' "$AQ_ROOT/inputs/genome_files.tsv" | while read k; do
      gzip -dc "$AQ_ROOT/inputs/proteins/$k.faa.gz" | awk -v k="$k" '/^>/{split($1,a,">"); print ">" k "|" a[2]; next}{gsub(/\*/,""); print}' >> cluster/$S.faa
    done
    $SX $IMG/mmseqs2_13.45111.sif mmseqs easy-cluster cluster/$S.faa cluster/$S tmp/mm_$S --min-seq-id 0.9 -c 0.8 --cov-mode 0 --cluster-mode 0 --threads $T > cluster/$S.log 2>&1
    rm -rf tmp/mm_$S cluster/${S}_all_seqs.fasta
  fi
  echo -e "$S\tproteins\t$(grep -c '>' cluster/$S.faa)\trepresentatives\t$(grep -c '>' cluster/${S}_rep_seq.fasta)"
  # chunks of $CH representatives
  awk -v n=$CH -v p="chunks/${S}_" 'BEGIN{c=0;f=""} /^>/{if(c%n==0){if(f!="")close(f); f=sprintf("%s%04d.faa",p,c/n)} c++} {print > f}' cluster/${S}_rep_seq.fasta
done
ls chunks | wc -l
# Swiss-Prot sequence search (DIAMOND blastp, sensitive mode, E <= 1e-5, best hit)
gzip -dc "$AQ_ROOT/db/swissprot/uniprot_sprot.fasta.gz" > sprot/sprot.fasta
$SX $IMG/diamond_2.1.11.sif diamond makedb --in sprot/sprot.fasta -d sprot/sprot --threads $T > sprot/makedb.log 2>&1
for S in WGS MAG; do
  $SX $IMG/diamond_2.1.11.sif diamond blastp -q cluster/${S}_rep_seq.fasta -d sprot/sprot -o sprot/$S.sprot.tsv --sensitive -e 1e-5 --max-target-seqs 1 --threads $T \
     --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore qcovhsp scovhsp > sprot/$S.diamond.log 2>&1
  echo -e "$S\tswissprot_hits\t$(cut -f1 sprot/$S.sprot.tsv | sort -u | wc -l)"
done
rm -f sprot/sprot.fasta
