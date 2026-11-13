#!/bin/bash
#SBATCH --job-name=aqD_map
#SBATCH --partition=shared
#SBATCH --cpus-per-task=8
#SBATCH --time=01:00:00
#SBATCH --output=logs/genusmap_%j.out
set -euo pipefail
: "${AQ_ROOT:?set AQ_ROOT, see reproduction/env.example.sh}"; : "${AQ_WORK:?set AQ_WORK, see reproduction/env.example.sh}"
mkdir -p "$AQ_WORK/D_profiles"
python3 "${AQ_SCRIPTS:-$AQ_ROOT/scripts/pkg}/D_profiles/scripts/20_ncbi_gtdb_genus_map.py" "$AQ_ROOT/db/gtdb/bac120_metadata_r226.tsv.gz" "$AQ_ROOT/db/gtdb/ar53_metadata_r226.tsv.gz" > "$AQ_WORK/D_profiles/ncbi_to_gtdb_genus.tsv"
wc -l "$AQ_WORK/D_profiles/ncbi_to_gtdb_genus.tsv"
