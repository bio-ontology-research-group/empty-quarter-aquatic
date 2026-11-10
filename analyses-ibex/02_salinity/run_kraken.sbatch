#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --job-name=osmo_kraken
#SBATCH --time=6:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/02_salinity/logs/kraken_%j.out
#SBATCH --error=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/02_salinity/logs/kraken_%j.err

set -euo pipefail
module load kraken2/2.1.3/gnu-12.2.0
module load bracken/2.8

BASE=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/02_salinity
DB=/ibex/scratch/projects/c2014/lizard/kraken_standard_db
OUT=$BASE/kraken
mkdir -p $OUT
CULT=/ibex/scratch/projects/c2014/EmptyQuarter_Data/processed/sequencing-results/cultures

declare -A R
R[70]=$CULT/08_59-SR1-70/fastq/08_59-SR1-70.fastq.gz
R[150]=$CULT/09_59-SR1-150/fastq/09_59-SR1-150.fastq.gz

# build bracken kmer distribution for this DB if missing (ONT ~ use read len 300? use 100 default for long reads kmer)
if [ ! -f $DB/database150mers.kmer_distrib ]; then
  echo "[`date`] building bracken db (k=35,l=150) -- writable copy"
  WDB=$BASE/kraken_db_bracken
  mkdir -p $WDB
  cp -n $DB/hash.k2d $DB/opts.k2d $DB/taxo.k2d $WDB/ 2>/dev/null || true
  # need taxonomy dmp files for bracken-build; try link from DB dir
  bracken-build -d $WDB -t 32 -k 35 -l 150 || echo "bracken-build failed, continuing with kraken only"
  USEDB=$WDB
else
  USEDB=$DB
fi

for s in 70 150; do
  echo "[`date`] kraken2 $s"
  kraken2 --db $DB --threads 32 --report $OUT/${s}.kreport --output $OUT/${s}.kout --use-names ${R[$s]}
  echo "[`date`] bracken genus $s"
  if [ -f $USEDB/database150mers.kmer_distrib ]; then
    bracken -d $USEDB -i $OUT/${s}.kreport -o $OUT/${s}.bracken.genus -r 150 -l G -t 5 || echo "bracken G failed for $s"
    bracken -d $USEDB -i $OUT/${s}.kreport -o $OUT/${s}.bracken.species -r 150 -l S -t 5 || echo "bracken S failed for $s"
  else
    echo "no kmer_distrib; using kraken report genus rows only"
  fi
done
echo "[`date`] DONE"
