#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --job-name=smetana_run
#SBATCH --time=2-00:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/09_metabolic_complementarity/logs/run_all_%j.out
#SBATCH --error=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/09_metabolic_complementarity/logs/run_all_%j.err
set -e
ROOT=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/09_metabolic_complementarity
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
