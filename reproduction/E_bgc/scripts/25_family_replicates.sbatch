#!/bin/bash
#SBATCH --job-name=aq_gcf_rep
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/gcf_replicates_%j.out
# Family assignment in BiG-SCAPE 2.0.0 (affinity propagation) starts from random noise without a fixed seed.
# This step repeats it with seeds 0..999 on the distances stored by step 20.
set -euo pipefail
: "${AQ_WORK:?set AQ_WORK, see reproduction/env.example.sh}"
module load big-scape/2.0.0
export PYTHONPATH=$(dirname "$(readlink -f "$(which bigscape.py)")"):${PYTHONPATH:-}
cd "$AQ_WORK/E_bgc/bigscape2"
python "$AQ_REPO/reproduction/E_bgc/scripts/25_family_replicates.py" big-scape_output/big-scape_output.db 0.3 1000 family_replicates_c0.3.tsv
gzip -f family_replicates_c0.3.tsv
