#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --job-name=osmo_kpfp
#SBATCH --time=6:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=400G
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/02_salinity/logs/kpfp_%j.out
#SBATCH --error=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/02_salinity/logs/kpfp_%j.err

set -euo pipefail
module load kraken2/2.1.3/gnu-12.2.0
module load bracken/2.8

BASE=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/02_salinity
DB=/ibex/scratch/projects/c2014/EmptyQuarter_Data/soil/databases/kraken
OUT=$BASE/kraken_pfp
mkdir -p $OUT
CULT=/ibex/scratch/projects/c2014/EmptyQuarter_Data/processed/sequencing-results/cultures
declare -A R
R[70]=$CULT/08_59-SR1-70/fastq/08_59-SR1-70.fastq.gz
R[150]=$CULT/09_59-SR1-150/fastq/09_59-SR1-150.fastq.gz

for s in 70 150; do
  echo "[`date`] kraken2 PFP $s"
  kraken2 --db $DB --threads 32 --report $OUT/${s}.kreport --output $OUT/${s}.kout --use-names ${R[$s]}
  echo "[`date`] bracken genus $s"
  bracken -d $DB -i $OUT/${s}.kreport -o $OUT/${s}.bracken.genus -r 150 -l G -t 5 || echo "bracken G failed $s"
  bracken -d $DB -i $OUT/${s}.kreport -o $OUT/${s}.bracken.species -r 150 -l S -t 5 || echo "bracken S failed $s"
done
echo "[`date`] DONE"
