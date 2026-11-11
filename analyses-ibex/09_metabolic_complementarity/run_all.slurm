#!/bin/bash
#SBATCH --partition=batch
#SBATCH --job-name=smetana_run
#SBATCH --time=2-00:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=logs/run_all_%j.out
#SBATCH --error=logs/run_all_%j.err
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
set -e
ROOT=${EQ_WORK_DIR}/09_metabolic_complementarity
MAMBA=$ROOT/micromamba/envs/metabolism
export PATH=$MAMBA/bin:$PATH
export SMETANA_BIN=$MAMBA/bin/smetana
# reframed solver: SCIP via pyscipopt (only available MILP backend in this env)
export SMETANA_SOLVER=$(cat $ROOT/results/.working_solver 2>/dev/null || echo scip)
echo "using solver: $SMETANA_SOLVER"
cd $ROOT
$MAMBA/bin/python define_communities.py crosswalk.tsv communities
$MAMBA/bin/python build_media.py crosswalk.tsv communities
$MAMBA/bin/python run_smetana.py
echo "RUN_ALL DONE"
