#!/bin/bash
# Download the Foldseek AFDB50 target database (Alphafold/UniProt50-minimal: amino acids + 3Di,
# no C-alpha coordinates, which ProstT5-predicted queries cannot use anyway) and record its version.
#SBATCH --job-name=C_afdb50_dl
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --partition=batch
#SBATCH --output=logs/afdb50_dl_%j.out
set -euo pipefail
: "${C_WORK:?set C_WORK, see reproduction/env.example.sh}"; : "${FOLDSEEK_BIN:?set FOLDSEEK_BIN, see reproduction/env.example.sh}"
DB=${AFDB50_DB:-$C_WORK/db/afdb50/afdb50}
mkdir -p "$(dirname "$DB")" "$C_WORK/tmp/afdb50_dl"
export TMPDIR=$C_WORK/tmp/afdb50_dl
"$FOLDSEEK_BIN" version
curl -sI https://foldseek.steineggerlab.workers.dev/ | head -3 || true
"$FOLDSEEK_BIN" databases Alphafold/UniProt50-minimal "$DB" "$C_WORK/tmp/afdb50_dl" --threads 8
ls -la "$(dirname "$DB")"
cat "${DB}.version" 2>/dev/null || true
wc -l < "${DB}.index"
rm -rf "$C_WORK/tmp/afdb50_dl"
