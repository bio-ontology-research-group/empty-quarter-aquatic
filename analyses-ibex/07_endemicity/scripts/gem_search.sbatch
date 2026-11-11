#!/bin/bash
#SBATCH --job-name=eq07_gem
#SBATCH --partition=batch
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --output=logs/gem_search_%j.out
#SBATCH --error=logs/gem_search_%j.err
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
set -e
SK=${SKANI:-skani}
WD=${EQ_WORK_DIR}/07_endemicity
DB=$WD/gem_skani_db
T=${SLURM_CPUS_PER_TASK:-32}
echo "=== sketch GEM ==="; date
echo "GEM refs: $(wc -l < $WD/scripts/gem_ref_paths.txt)"
rm -rf $DB
$SK sketch -l $WD/scripts/gem_ref_paths.txt -o $DB -t $T
echo "=== search 211 vs GEM ==="; date
$SK search --qi -d $DB $(cat $WD/scripts/query_paths.txt) \
   -o $WD/results/eq_vs_gem.tsv -t $T -s 75 2>$WD/logs/search_gem.err
echo "result rows: $(wc -l < $WD/results/eq_vs_gem.tsv)"
echo "=== DONE GEM search ==="; date
echo "=== combined classification (GTDB + GEM) ==="
python3 $WD/scripts/classify_combined.py
echo "=== ALL DONE ==="; date
