#!/bin/bash
# Re-execute the original SMETANA cross-feeding analysis (analyses-ibex/09_metabolic_complementarity:
# define_communities.py, build_media.py, run_smetana.py, recover_mro_v2.py, unchanged) on one model set.
#   sbatch 04_smetana_rerun.sbatch orig  -> shipped models ($EQ_ORIG_MODELS)
#   sbatch 04_smetana_rerun.sbatch reb   -> rebuilt models ($C_WORK/rebuilt)
# Community membership comes from the crosswalk the original run used ($ORIG_CROSSWALK, the
# 09_metabolic_complementarity/crosswalk.tsv of the original work tree, including its MR59-10 row that
# points to the MR59-100 model); only the model directory prefix of model_path is replaced.
# Environment: the original micromamba env (smetana 1.2.1, reframed 1.6.0, PySCIPOpt 6.2.1, solver SCIP).
#SBATCH --job-name=C_smetana
#SBATCH --cpus-per-task=8
#SBATCH --mem=80G
#SBATCH --time=3-00:00:00
#SBATCH --partition=batch
#SBATCH --output=logs/smetana_%j.out
set -euo pipefail
: "${C_WORK:?set C_WORK, see reproduction/env.example.sh}"; : "${EQ_SMETANA_ENV:?set EQ_SMETANA_ENV, see reproduction/env.example.sh}"; : "${ORIG_CROSSWALK:?set ORIG_CROSSWALK, see reproduction/env.example.sh}"
: "${PKG_09:?set PKG_09, see reproduction/env.example.sh}"
SET=${1:?set 1, see reproduction/env.example.sh}
case $SET in orig) MODELS=${EQ_ORIG_MODELS:?set EQ_ORIG_MODELS, see reproduction/env.example.sh};; reb) MODELS=$C_WORK/rebuilt;; pkg) MODELS=$C_WORK/rebuilt_pkgseq;; esac
RUN=$C_WORK/rerun/smetana_$SET
mkdir -p "$RUN/results" "$RUN/logs"
cp "$PKG_09"/{define_communities.py,build_media.py,run_smetana.py,recover_mro_v2.py} "$RUN/"
sed -E "s#[^\t]*/gapsmith_models/#${MODELS}/#" "$ORIG_CROSSWALK" > "$RUN/crosswalk.tsv"
export PATH=$EQ_SMETANA_ENV/bin:$PATH TMPDIR=$C_WORK/tmp
export SMETANA_BIN=$EQ_SMETANA_ENV/bin/smetana SMETANA_SOLVER=scip
python -c "import reframed, smetana, cobra, pyscipopt; print('reframed', reframed.__version__, 'cobra', cobra.__version__, 'pyscipopt', pyscipopt.__version__)"
pip show smetana 2>/dev/null | grep -i ^version
cd "$RUN"
echo "[$(date -Iseconds)] define/build"
python define_communities.py crosswalk.tsv communities
python build_media.py crosswalk.tsv communities
echo "[$(date -Iseconds)] run_smetana"
python run_smetana.py
echo "[$(date -Iseconds)] recover_mro_v2"
python recover_mro_v2.py
echo "[$(date -Iseconds)] done"; ls -la results
