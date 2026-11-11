#!/bin/bash
#SBATCH --partition=batch
#SBATCH --job-name=B50_gnmd
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --array=0-210%40
#SBATCH --output=logs/B50_%A_%a.out
# Per-genome mobile-element calls on the staged package inputs, one array task per genome:
#   geNomad end-to-end (contig classification chromosome / plasmid / virus; marker and ConjScan gene
#   annotation), as in analyses-ibex/04_plasmid_hgt/genomad_array.sh;
#   DefenseFinder on the protein set and CRISPRCasTyper on the assembly, as in
#   analyses-ibex/13_mobilome_contrast/scripts/run_mobilome.sbatch.
# Usage: source reproduction/env.sh; sbatch --chdir=$B_WORK 50_genomad_mobilome.sbatch
set -uo pipefail
: "${B_WORK:?set B_WORK, see reproduction/env.example.sh}"; : "${CONDA_ROOT:?set CONDA_ROOT, see reproduction/env.example.sh}"; : "${GENOMAD_DB:?set GENOMAD_DB, see reproduction/env.example.sh}"; : "${CCTYPER_DB:?set CCTYPER_DB, see reproduction/env.example.sh}"
export TMPDIR=$B_WORK/tmp/gnmd_${SLURM_ARRAY_TASK_ID}; mkdir -p $TMPDIR
FNA=$(ls $B_WORK/inputs/genomes/*.fna | sed -n "$((SLURM_ARRAY_TASK_ID+1))p")
KEY=$(basename $FNA .fna); FAA=$B_WORK/inputs/proteins/$KEY.faa
echo "task $SLURM_ARRAY_TASK_ID key $KEY"
source $CONDA_ROOT/etc/profile.d/conda.sh

G=$B_WORK/50_genomad/$KEY
if ! ls $G/*_summary/*_plasmid_summary.tsv >/dev/null 2>&1; then
  conda activate genomad-env
  rm -rf $G; mkdir -p $G
  genomad end-to-end --cleanup --threads $SLURM_CPUS_PER_TASK $FNA $G $GENOMAD_DB > $G.log 2>&1 || echo "GENOMAD_FAIL $KEY"
  conda deactivate
fi

D=$B_WORK/55_defensefinder/$KEY
if ! ls $D/*_defense_finder_systems.tsv >/dev/null 2>&1; then
  conda activate defensefinder
  rm -rf $D; mkdir -p $D
  defense-finder run -w $SLURM_CPUS_PER_TASK -o $D $FAA > $D/run.log 2>&1 || echo "DF_FAIL $KEY"
  conda deactivate
fi

C=$B_WORK/56_cctyper/$KEY
if [ ! -f $C/.done ]; then
  module load crisprcastyper/1.8.0
  rm -rf $C; mkdir -p $(dirname $C)
  cctyper -t $SLURM_CPUS_PER_TASK --db ${CCTYPER_DB} $FNA $C > $C.log 2>&1 && touch $C/.done || echo "CC_FAIL $KEY"
  module unload crisprcastyper/1.8.0
fi
rm -rf $TMPDIR
echo "task done $KEY"
