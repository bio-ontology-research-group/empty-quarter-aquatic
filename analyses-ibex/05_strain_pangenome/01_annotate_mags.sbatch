#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --job-name=mag_prokka
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --array=0-10
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/05_strain_pangenome/logs/prokka_%A_%a.out
#SBATCH --error=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/05_strain_pangenome/logs/prokka_%A_%a.err

set -euo pipefail
module load prokka/1.14.6

MFA=/ibex/scratch/projects/c2014/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/EQ_MAG_TN_updated/MAG_assembly_fasta
OUT=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/05_strain_pangenome/mag_prokka

# 11 MAG keys missing prokka GFFs
KEYS=(
METAMDBG-CONCOCT-59-WR1_11
METAMDBG-CONCOCT-59-WR1_13
METAMDBG-MaxBin2-59-WR1.006_sub
METAMDBG-MetaBAT2-59-WR1.6
FLYE-CONCOCT-59-WR2_2
FLYE-MaxBin2-59-WR2.001
FLYE-MaxBin2-59-MD1.005
FLYE-MetaBAT2-59-MD1.2
FLYE-MaxBin2-59-MD2.002_sub
FLYE-MetaBAT2-59-MD2.6_sub
FLYE-MaxBin2-59-SR1-150.001
)

KEY=${KEYS[$SLURM_ARRAY_TASK_ID]}
# prokka dislikes some characters in --prefix; sanitize for the locus tag/prefix only
PREFIX=$(echo "$KEY" | tr '.-' '__')

prokka --cpus 8 --kingdom Bacteria --addgenes \
  --outdir "$OUT/$KEY" --prefix "$PREFIX" --locustag "$PREFIX" \
  --force "$MFA/$KEY.fasta"

echo "DONE $KEY -> $OUT/$KEY/$PREFIX.gff"
