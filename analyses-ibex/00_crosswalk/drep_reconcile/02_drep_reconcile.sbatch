#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --job-name=drep_aq_reconcile
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=120G
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/00_crosswalk/drep_reconcile/slurm-%j.out
#SBATCH --error=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/00_crosswalk/drep_reconcile/slurm-%j.err

set -euo pipefail
BASE=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/00_crosswalk/drep_reconcile
GDIR=$BASE/genomes
THREADS=32

source /ibex/scratch/projects/c2014/rob/miniconda3/etc/profile.d/conda.sh

echo "=== staged genomes ==="
ls "$GDIR"/*.fa | wc -l

###############################################################################
# 1. CheckM2 quality on all staged genomes -> genomeInfo.csv
###############################################################################
CHECKM2_OUT=$BASE/checkm2
QR=$CHECKM2_OUT/quality_report.tsv
if [ ! -s "$QR" ]; then
  conda activate checkm2
  echo "=== running CheckM2 predict ==="
  CHECKM2DB=/ibex/scratch/projects/c2014/rob/metagenomics/databases/checkm2/CheckM2_database/uniref100.KO.1.dmnd
  export CHECKM2DB
  DBOPT="--database_path $CHECKM2DB"
  echo "DBOPT=$DBOPT"
  rm -rf "$CHECKM2_OUT"
  checkm2 predict --threads $THREADS --input "$GDIR" -x fa \
      --output-directory "$CHECKM2_OUT" $DBOPT --force
  conda deactivate
fi

echo "=== building genomeInfo.csv ==="
# CheckM2 quality_report.tsv cols: Name  Completeness  Contamination ...
# dRep genomeInfo wants: genome,completeness,contamination  (genome = basename with extension)
awk -F'\t' 'NR==1{next} {printf "%s.fa,%s,%s\n", $1, $2, $3}' "$QR" > "$BASE/genomeInfo.body.csv"
echo "genome,completeness,contamination" > "$BASE/genomeInfo.csv"
cat "$BASE/genomeInfo.body.csv" >> "$BASE/genomeInfo.csv"
echo "genomeInfo rows (excl header): $(($(wc -l < $BASE/genomeInfo.csv)-1))"

###############################################################################
# 2. dRep dereplicate with the paper's stated parameters
#    secondary ANI 0.95, min aligned fraction 0.30, ANImf algorithm,
#    internal quality filter completeness>=50 / contamination<=10
###############################################################################
conda activate drep
DREP_OUT=$BASE/drep_out
rm -rf "$DREP_OUT"
echo "=== running dRep dereplicate ==="
dRep dereplicate "$DREP_OUT" \
  -g "$GDIR"/*.fa \
  -p $THREADS \
  --S_algorithm ANImf \
  -pa 0.9 -sa 0.95 -nc 0.30 \
  -comp 50 -con 10 \
  --genomeInfo "$BASE/genomeInfo.csv"

###############################################################################
# 3. Report
###############################################################################
echo "================ RECONCILE SUMMARY ================"
echo "Input genomes (staged):     $(ls $GDIR/*.fa | wc -l)"
if [ -f "$DREP_OUT/data_tables/Bdb.csv" ]; then
  echo "Genomes passing comp>=50/con<=10 (entered clustering): $(($(wc -l < $DREP_OUT/data_tables/Bdb.csv)-1))"
fi
if [ -f "$DREP_OUT/data_tables/Cdb.csv" ]; then
  echo "Secondary (species-level) clusters: $(tail -n +2 $DREP_OUT/data_tables/Cdb.csv | cut -d, -f2 | sort -u | wc -l)"
fi
if [ -f "$DREP_OUT/data_tables/Wdb.csv" ]; then
  echo "Dereplicated representatives (Wdb): $(($(wc -l < $DREP_OUT/data_tables/Wdb.csv)-1))"
fi
echo "Genomes filtered out by quality: see $DREP_OUT/log + Cdb vs input"
echo "Output: $DREP_OUT"
echo "=================================================="
