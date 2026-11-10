#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --job-name=drep_aq_211
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=120G
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/00_crosswalk/drep_reconcile/run211/slurm-%j.out
#SBATCH --error=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/00_crosswalk/drep_reconcile/run211/slurm-%j.err

set -euo pipefail
BASE=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/00_crosswalk/drep_reconcile
RUN=$BASE/run211
GDIR=$RUN/genomes
THREADS=32
NEWFA=/ibex/scratch/projects/c2014/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/assembly_fasta/37_MR59-10_bin1_assembly.fa
NEWKEY=37_MR59-10_bin1

mkdir -p "$RUN" "$GDIR"
source /ibex/scratch/projects/c2014/rob/miniconda3/etc/profile.d/conda.sh

###############################################################################
# 1. Build 211-genome input: existing 210 staged symlinks + MR59-10 bin1
###############################################################################
ln -sf "$BASE"/genomes/*.fa "$GDIR"/
ln -sf "$NEWFA" "$GDIR/${NEWKEY}.fa"
echo "=== staged genomes (expect 211) ==="
ls "$GDIR"/*.fa | wc -l

###############################################################################
# 2. CheckM2 on ONLY MR59-10, then append to a copy of the 210 genomeInfo
###############################################################################
CK=$RUN/checkm2_mr59-10
QR=$CK/quality_report.tsv
if [ ! -s "$QR" ]; then
  conda activate checkm2
  CHECKM2DB=/ibex/scratch/projects/c2014/rob/metagenomics/databases/checkm2/CheckM2_database/uniref100.KO.1.dmnd
  export CHECKM2DB
  mkdir -p "$RUN/newgenome"
  ln -sf "$NEWFA" "$RUN/newgenome/${NEWKEY}.fa"
  rm -rf "$CK"
  checkm2 predict --threads $THREADS --input "$RUN/newgenome" -x fa \
      --output-directory "$CK" --database_path "$CHECKM2DB" --force
  conda deactivate
fi
echo "=== MR59-10 CheckM2 ==="
awk -F'\t' 'NR>1{print "MR59-10  completeness="$2"  contamination="$3}' "$QR"

echo "=== building genomeInfo (210 + MR59-10) ==="
# Start from the validated 210-genome genomeInfo
cp "$BASE/genomeInfo.csv" "$RUN/genomeInfo.csv"
awk -F'\t' 'NR>1{printf "%s.fa,%s,%s\n", $1, $2, $3}' "$QR" >> "$RUN/genomeInfo.csv"
echo "genomeInfo rows (excl header): $(($(wc -l < $RUN/genomeInfo.csv)-1))"
# pass/fail of MR59-10
awk -F'\t' 'NR>1{ if($2>=50 && $3<=10) print "MR59-10 PASSES quality filter (comp>=50,con<=10)"; else print "MR59-10 FAILS quality filter"}' "$QR"

###############################################################################
# 3. dRep dereplicate, SAME parameters as the 210 run
###############################################################################
conda activate drep
DREP_OUT=$RUN/drep_out
rm -rf "$DREP_OUT"
echo "=== running dRep dereplicate (211 genomes) ==="
dRep dereplicate "$DREP_OUT" \
  -g "$GDIR"/*.fa \
  -p $THREADS \
  --S_algorithm ANImf \
  -pa 0.9 -sa 0.95 -nc 0.30 \
  -comp 50 -con 10 \
  --genomeInfo "$RUN/genomeInfo.csv"

###############################################################################
# 4. Report
###############################################################################
echo "================ RUN211 SUMMARY ================"
echo "Input genomes (staged):     $(ls $GDIR/*.fa | wc -l)"
[ -f "$DREP_OUT/data_tables/Bdb.csv" ] && echo "Genomes passing comp>=50/con<=10: $(($(wc -l < $DREP_OUT/data_tables/Bdb.csv)-1))"
[ -f "$DREP_OUT/data_tables/Cdb.csv" ] && echo "Secondary (species-level) clusters: $(tail -n +2 $DREP_OUT/data_tables/Cdb.csv | cut -d, -f2 | sort -u | wc -l)"
[ -f "$DREP_OUT/data_tables/Wdb.csv" ] && echo "Dereplicated representatives (Wdb): $(($(wc -l < $DREP_OUT/data_tables/Wdb.csv)-1))"
# which cluster does MR59-10 land in, and is it alone?
if [ -f "$DREP_OUT/data_tables/Cdb.csv" ]; then
  CL=$(awk -F, -v g="${NEWKEY}.fa" '$1==g{print $2}' "$DREP_OUT/data_tables/Cdb.csv")
  echo "MR59-10 secondary_cluster: $CL"
  echo "MR59-10 cluster members: $(awk -F, -v c="$CL" 'NR>1 && $2==c{print $1}' "$DREP_OUT/data_tables/Cdb.csv" | tr '\n' ' ')"
fi
echo "Output: $DREP_OUT"
echo "==============================================="
