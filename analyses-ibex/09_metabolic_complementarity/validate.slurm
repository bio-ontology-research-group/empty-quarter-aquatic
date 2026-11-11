#!/bin/bash
#SBATCH --partition=debug
#SBATCH --job-name=smetana_val
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=logs/validate_%j.out
#SBATCH --error=logs/validate_%j.err
: "${EQ_METAGENOMICS_SCRATCH:?set EQ_METAGENOMICS_SCRATCH; see analyses-ibex/env.example.sh}"
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
set -e
ROOT=${EQ_WORK_DIR}/09_metabolic_complementarity
MAMBA=$ROOT/micromamba/envs/metabolism
export PATH=$MAMBA/bin:$PATH
SMETANA_BIN=$MAMBA/bin/smetana
# reframed solver: SCIP via pyscipopt is the available MILP backend in this env
# (CPLEX/Gurobi modules expose only binaries, not the python API reframed needs).
SOLVER=scip
cd $ROOT
mkdir -p results

echo "=== python/env check ==="
$MAMBA/bin/python -c "import reframed, cobra, pyscipopt; print('reframed', reframed.__version__, 'cobra', cobra.__version__, 'pyscipopt', pyscipopt.__version__)"
$MAMBA/bin/python -c "import reframed.solvers as s; print('reframed solvers:', list(s.solvers.keys()))"

echo "=== build communities + media ==="
$MAMBA/bin/python define_communities.py crosswalk.tsv communities
$MAMBA/bin/python build_media.py crosswalk.tsv communities

echo "=== validation: Allorhizobium(rubisco) + Hydrogenophaga(nif) + Allorhizobium pair (S60) ==="
A=${EQ_METAGENOMICS_SCRATCH}/06_aquatic_scavenging/gapsmith_models/41_MR60-2/41_MR60-2-filled.xml
B=${EQ_METAGENOMICS_SCRATCH}/06_aquatic_scavenging/gapsmith_models/FLYE-MaxBin2-60-BF1.002/FLYE-MaxBin2-60-BF1.002-filled.xml
C=${EQ_METAGENOMICS_SCRATCH}/06_aquatic_scavenging/gapsmith_models/14_MR60-28/14_MR60-28-filled.xml

echo "--- global mode (MRO/MIP) ---"
$SMETANA_BIN --flavor fbc2 --mediadb communities/media_db.tsv -m AQ \
   --solver $SOLVER -o results/VALIDATION -g "$A" "$B" "$C"
echo "--- detailed mode (cross-feeding) ---"
$SMETANA_BIN --flavor fbc2 --mediadb communities/media_db.tsv -m AQ \
   --solver $SOLVER -o results/VALIDATION -d "$A" "$B" "$C"

echo "=== validation global output ==="
cat results/VALIDATION_global.tsv 2>/dev/null || echo "no global tsv"
echo "=== validation detailed head ==="
head -20 results/VALIDATION_detailed.tsv 2>/dev/null || echo "no detailed tsv"
echo "$SOLVER" > results/.working_solver
echo "VALIDATE DONE"
