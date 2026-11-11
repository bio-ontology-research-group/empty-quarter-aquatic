#!/bin/bash
# Re-execute analyses-ibex/11_darkmatter_context/scripts/dm_context.py (unchanged) with the gapsmith
# Reactions.tbl of one model set, so the model-gap linkage of the unannotated protein families
# (Text S2: 393 / 57 / 15 / 11 families, NPF0086) is recomputed.
#   sbatch 05_darkmatter_rerun.sbatch orig|reb
# dm_context.py reads ${EQ_METAGENOMICS_SCRATCH}/06_aquatic_scavenging/gapsmith_models,
# ${EQ_WORK_DIR}/00_crosswalk/crosswalk.tsv and ${IBEX_SCRATCH}/EmptyQuarter_Data/... (MCL families,
# Prokka GFFs); a per-run root with symlinks supplies the first two.
#SBATCH --job-name=C_darkmatter
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --partition=batch
#SBATCH --output=logs/darkmatter_%j.out
set -euo pipefail
: "${C_WORK:?set C_WORK, see reproduction/env.example.sh}"; : "${EQ_TOOLS:?set EQ_TOOLS, see reproduction/env.example.sh}"; : "${IBEX_SCRATCH:?set IBEX_SCRATCH, see reproduction/env.example.sh}"; : "${ORIG_00_CROSSWALK:?set ORIG_00_CROSSWALK, see reproduction/env.example.sh}"; : "${PKG_11:?set PKG_11, see reproduction/env.example.sh}"
SET=${1:?set 1, see reproduction/env.example.sh}
case $SET in orig) MODELS=${EQ_ORIG_MODELS:?set EQ_ORIG_MODELS, see reproduction/env.example.sh};; reb) MODELS=$C_WORK/rebuilt;; pkg) MODELS=$C_WORK/rebuilt_pkgseq;; esac
R=$C_WORK/rerun/darkmatter_$SET
mkdir -p "$R/root/06_aquatic_scavenging" "$R/work/00_crosswalk"
ln -sfn "$MODELS" "$R/root/06_aquatic_scavenging/gapsmith_models"
ln -sfn "$ORIG_00_CROSSWALK" "$R/work/00_crosswalk/crosswalk.tsv"
export EQ_METAGENOMICS_SCRATCH=$R/root EQ_WORK_DIR=$R/work IBEX_SCRATCH TMPDIR=$C_WORK/tmp
${COBRA_PY:-$EQ_TOOLS/cobra-venv/bin/python} "$PKG_11/dm_context.py"
ls -la "$R/work/11_darkmatter_context"
