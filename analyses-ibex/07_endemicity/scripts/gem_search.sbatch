#!/bin/bash
#SBATCH --job-name=eq07_gem
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/07_endemicity/logs/gem_search_%j.out
#SBATCH --error=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/07_endemicity/logs/gem_search_%j.err
set -e
SK=/ibex/sw/rl9c/gtdb-tk/2.5.2/rl9.4_conda3/Miniconda3/envs/gtdbtk_v2.5.2/bin/skani
WD=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/07_endemicity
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
