#!/bin/bash
#SBATCH --partition=batch
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --job-name=B60_summ
#SBATCH --output=logs/B60_summ_%j.out
# Reduce the bulky outputs in $B_WORK to the small tables in $B_RESULTS (run where B_WORK is).
# Usage: source reproduction/env.sh; sbatch --chdir=$B_WORK 60_summaries.sbatch [ORIGINAL_05_strain_pangenome_dir]
set -euo pipefail
: "${PKG_ROOT:?set PKG_ROOT, see reproduction/env.example.sh}"; : "${B_WORK:?set B_WORK, see reproduction/env.example.sh}"; : "${B_RESULTS:?set B_RESULTS, see reproduction/env.example.sh}"
S=$PKG_ROOT/reproduction/B_comparative/scripts
module load gtdb-tk/2.5.2 R/4.5.0/gnu-12.2.0        # python >= 3.9 (gtdb-tk environment) and R
python3 $S/52_genomad_summary.py --work $B_WORK --pkg $PKG_ROOT --out $B_RESULTS/genomad
python3 $S/56_mobilome_metrics.py $B_WORK $B_RESULTS/mobilome $PKG_ROOT
Rscript $S/57_mobilome_stats.R $B_RESULTS/mobilome
grep -h -m1 'defense-finder-models' $B_WORK/55_defensefinder/*/run.log | head -1 > $B_RESULTS/mobilome/df_models.txt
python3 $S/42_endemicity_summary.py --work40 $B_WORK/40_endemicity --pkg $PKG_ROOT --out $B_RESULTS/endemicity
cp $B_WORK/40_endemicity/versions.txt $B_RESULTS/endemicity/
python3 $S/31_pangenome_summary.py --work30 $B_WORK/30_pangenome ${1:+--orig-root $1} --out $B_RESULTS/pangenome
cp $B_WORK/30_pangenome/versions.txt $B_RESULTS/pangenome/
python3 $S/53_replicon_summary.py --work51 $B_WORK/51_replicon --out $B_RESULTS/replicon
mkdir -p $B_RESULTS/phylogeny
cp $B_WORK/10_phylogeny/*.tree $B_WORK/10_phylogeny/*.log $B_WORK/10_phylogeny/md5.txt $B_WORK/10_phylogeny/versions.txt $B_RESULTS/phylogeny/
