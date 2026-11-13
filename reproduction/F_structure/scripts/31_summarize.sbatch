#!/bin/bash
#SBATCH --job-name=aqF_sum
#SBATCH --partition=shared
#SBATCH --cpus-per-task=8
#SBATCH --time=02:00:00
#SBATCH --output=logs/structsum_%j.out
set -euo pipefail
: "${AQ_ROOT:?set AQ_ROOT, see reproduction/env.example.sh}"; : "${AQ_WORK:?set AQ_WORK, see reproduction/env.example.sh}"
python3 "${AQ_SCRIPTS:-$AQ_ROOT/scripts/pkg}/F_structure/scripts/30_summarize.py" "$AQ_WORK/F_structure" "$AQ_WORK/F_structure/summary"
