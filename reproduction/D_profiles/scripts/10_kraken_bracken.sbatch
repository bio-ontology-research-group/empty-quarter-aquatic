#!/bin/bash
# Enrichment metagenomes (Oxford Nanopore): human-read depletion, Kraken 2, Bracken (genus level).
# One exclusive node; pass the library index as argument or use an array (--array=1-9).
#   sbatch --account=<account> --array=1-9 --export=ALL,AQ_ROOT=...,AQ_WORK=... 10_kraken_bracken.sbatch
#SBATCH --job-name=aqD_kraken
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --time=12:00:00
#SBATCH --output=logs/kraken_%A_%a.out
set -euo pipefail
: "${AQ_ROOT:?set AQ_ROOT, see reproduction/env.example.sh}"; : "${AQ_WORK:?set AQ_WORK, see reproduction/env.example.sh}"
module load singularity
IMG=$AQ_ROOT/sw/images; SX="singularity exec -B $AQ_ROOT,$AQ_WORK"
LIBS=(01_60-WR1 02_60-MD1 03_60-BF1 04_59-WR1 05_59-WR2 06_59-MD1 07_59-MD2 08_59-SR1-70 09_59-SR1-150)
L=${LIBS[$((SLURM_ARRAY_TASK_ID-1))]}
T=${SLURM_CPUS_ON_NODE:-96}; [ "$T" -gt 96 ] && T=96
O=$AQ_WORK/D_profiles/kraken/$L; mkdir -p "$O"; cd "$O"
IN=$AQ_ROOT/inputs/metagenomes/$L.fastq.gz
# 1. remove reads mapping to GRCh38
$SX $IMG/minimap2_2.28.sif minimap2 -t $((T-4)) -ax map-ont --secondary=no "$AQ_ROOT/db/human/GRCh38_no_alt.fna.gz" "$IN" 2> minimap2.log \
  | $SX $IMG/samtools_1.21.sif samtools fastq -f 4 -@ 4 - 2> samtools.log | gzip -1 > nonhuman.fastq.gz
echo -e "library\treads_in\treads_nonhuman" > read_counts.tsv
echo -e "$L\t$(( $(zcat "$IN" | wc -l) / 4 ))\t$(( $(zcat nonhuman.fastq.gz | wc -l) / 4 ))" >> read_counts.tsv
# 2. Kraken 2 and Bracken (genus level)
$SX $IMG/kraken2_2.1.3.sif kraken2 --db "$AQ_ROOT/db/kraken" --threads $T --gzip-compressed --report kraken2.report.txt --output /dev/null nonhuman.fastq.gz 2> kraken2.log
$SX $IMG/bracken_2.9.sif bracken -d "$AQ_ROOT/db/kraken" -i kraken2.report.txt -o bracken.genus.tsv -w bracken.genus.report.txt -r ${BRACKEN_READ_LENGTH:-300} -l G -t ${BRACKEN_THRESHOLD:-10} > bracken.log 2>&1
rm -f nonhuman.fastq.gz
echo DONE $L
