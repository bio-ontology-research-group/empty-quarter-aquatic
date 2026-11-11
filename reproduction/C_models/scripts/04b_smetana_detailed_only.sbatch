#!/bin/bash
# SMETANA detailed (-d) runs of the three focal Site 60 communities only, for one model set, with the
# same membership, flags and environment as run_smetana.py (smetana --flavor fbc2 --solver scip -d,
# complete environment). Used to obtain the rebuilt-model cross-feeding results without waiting for
# the global runs of 04_smetana_rerun.sbatch.
#   sbatch 04b_smetana_detailed_only.sbatch reb|pkg|orig
#SBATCH --job-name=C_smd
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=2-00:00:00
#SBATCH --partition=batch
#SBATCH --array=1-3
#SBATCH --output=logs/smd_%x_%A_%a.out
set -euo pipefail
: "${C_WORK:?set C_WORK, see reproduction/env.example.sh}"; : "${EQ_SMETANA_ENV:?set EQ_SMETANA_ENV, see reproduction/env.example.sh}"; : "${ORIG_CROSSWALK:?set ORIG_CROSSWALK, see reproduction/env.example.sh}"; : "${PKG_09:?set PKG_09, see reproduction/env.example.sh}"
SET=${1:?set 1, see reproduction/env.example.sh}
case $SET in orig) MODELS=${EQ_ORIG_MODELS:?set EQ_ORIG_MODELS, see reproduction/env.example.sh};; reb) MODELS=$C_WORK/rebuilt;; pkg) MODELS=$C_WORK/rebuilt_pkgseq;; esac
R=$C_WORK/rerun/smd_$SET; mkdir -p "$R/results"
export PATH=$EQ_SMETANA_ENV/bin:$PATH TMPDIR=$C_WORK/tmp
cd "$R"
if [ ! -s communities/MANIFEST.tsv ]; then
  sed -E "s#[^\t]*/gapsmith_models/#${MODELS}/#" "$ORIG_CROSSWALK" > crosswalk.tsv
  python "$PKG_09/define_communities.py" crosswalk.tsv communities > define.log 2>&1 || true
fi
NAMES=(focal_s60_DoL_genera focal_s60_biofilm_DoL focal_s60_surfacewater_DoL)
N=${NAMES[$((SLURM_ARRAY_TASK_ID-1))]}
mapfile -t M < <(grep -v '^$' "communities/$N.tsv")
echo "[$(date -Iseconds)] $N ${#M[@]} models"
smetana --flavor fbc2 -o "results/$N" --solver scip -d "${M[@]}"
echo "[$(date -Iseconds)] done"; ls -la results
