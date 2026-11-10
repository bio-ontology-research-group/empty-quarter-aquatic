#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --job-name=aq_gtdbtk
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/12_phylo_trait/scripts/gtdbtk_%j.log
set -euo pipefail
module load gtdb-tk/2.5.2
W=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/12_phylo_trait
echo "GTDBTK_DATA_PATH=${GTDBTK_DATA_PATH:-UNSET}"
gtdbtk --version
cd $W
gtdbtk identify --batchfile $W/gtdbtk_batchfile.tsv --out_dir $W/gtdbtk --cpus 32
gtdbtk align --identify_dir $W/gtdbtk --out_dir $W/gtdbtk --cpus 32
echo "ALIGN_DONE"
ls -la $W/gtdbtk/align/
