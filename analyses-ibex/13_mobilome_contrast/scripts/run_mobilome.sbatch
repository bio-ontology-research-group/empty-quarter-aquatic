#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --job-name=aq_mob
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --array=0-20
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/13_mobilome_contrast/logs/mob_%A_%a.log

set -uo pipefail
W=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/13_mobilome_contrast
TASKS=$W/tasks.tsv
NTASKS=21
TID=${SLURM_ARRAY_TASK_ID:-0}

module load crisprcastyper/1.8.0
CCDB=/ibex/sw/rl9c/crisprcastyper/1.8.0/rl9.1_conda3/Miniconda3/envs/cctyper/db
source /ibex/scratch/projects/c2014/rob/miniconda3/etc/profile.d/conda.sh
conda activate defensefinder

i=-1
while IFS=$'\t' read -r id faa fna src site; do
  i=$((i+1))
  if [ $(( i % NTASKS )) -ne $TID ]; then continue; fi

  # ---- DefenseFinder on proteome ----
  dfo=$W/df_out/$id
  if ! ls "$dfo"/*_defense_finder_systems.tsv >/dev/null 2>&1; then
    rm -rf "$dfo"; mkdir -p "$dfo"
    defense-finder run -o "$dfo" "$faa" > "$dfo/run.log" 2>&1 || echo "DF_FAIL $id" >> $W/logs/df_fail.txt
  fi

  # ---- cctyper on nucleotide assembly ----
  cco=$W/cc_out/$id
  if [ ! -f "$cco/.done" ]; then
    rm -rf "$cco"
    cctyper -t 8 --db $CCDB "$fna" "$cco" > $W/logs/cc_${id}.log 2>&1 && touch "$cco/.done" || echo "CC_FAIL $id" >> $W/logs/cc_fail.txt
  fi
done < "$TASKS"

echo "TASK $TID DONE"
