#!/bin/bash
# Phylogenetic tree of the amplicon sequence variants (for UniFrac distances): MAFFT alignment and FastTree,
# midpoint rooting is done in 70_diversity.R.
#SBATCH --job-name=aqD_tree
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --time=04:00:00
#SBATCH --output=logs/asvtree_%j.out
set -euo pipefail
: "${AQ_ROOT:?set AQ_ROOT, see reproduction/env.example.sh}"; : "${AQ_WORK:?set AQ_WORK, see reproduction/env.example.sh}"; : "${AQ_NXF_IMAGES:?set AQ_NXF_IMAGES, see reproduction/env.example.sh}"
module load singularity
SX="singularity exec -B $AQ_ROOT,$AQ_WORK $AQ_NXF_IMAGES/qiime2-amplicon-2024.10.img"
O=$AQ_WORK/D_profiles/tree; mkdir -p "$O"; cd "$O"
$SX mafft --version 2>&1 | head -1; $SX FastTree 2>&1 | head -1 || true
$SX mafft --auto --thread ${SLURM_CPUS_ON_NODE:-64} "$AQ_WORK/D_profiles/ampliseq/results/dada2/ASV_seqs.fasta" > ASV_aligned.fasta 2> mafft.log
OMP_NUM_THREADS=${SLURM_CPUS_ON_NODE:-64} $SX FastTreeMP -nt -gtr -gamma ASV_aligned.fasta > ASV_tree.nwk 2> fasttree.log || $SX FastTree -nt -gtr -gamma ASV_aligned.fasta > ASV_tree.nwk 2> fasttree.log
ls -la ASV_tree.nwk; grep -c ">" ASV_aligned.fasta
