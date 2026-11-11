#!/bin/bash
#SBATCH --partition=batch
#SBATCH --job-name=aq_gtdbtk
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --output=logs/gtdbtk_%j.log
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
: "${GTDBTK_DATA_PATH:?set GTDBTK_DATA_PATH; see analyses-ibex/env.example.sh}"
set -euo pipefail
module load gtdb-tk/2.5.2
W=${EQ_WORK_DIR}/12_phylo_trait
echo "GTDBTK_DATA_PATH=${GTDBTK_DATA_PATH:-UNSET}"
gtdbtk --version
cd $W
gtdbtk identify --batchfile $W/gtdbtk_batchfile.tsv --out_dir $W/gtdbtk --cpus 32
gtdbtk align --identify_dir $W/gtdbtk --out_dir $W/gtdbtk --cpus 32
echo "ALIGN_DONE"
ls -la $W/gtdbtk/align/
