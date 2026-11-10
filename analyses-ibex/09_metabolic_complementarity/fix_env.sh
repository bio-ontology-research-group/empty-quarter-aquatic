#!/bin/bash
# Contingency: finish the metabolism env without the stalling pyscipopt download.
# CPLEX/Gurobi are our MILP solvers, so pyscipopt (SCIP) is optional for reframed.
set -e
ROOT=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/09_metabolic_complementarity
MAMBA=$ROOT/micromamba/envs/metabolism
PIP=$MAMBA/bin/pip
# install smetana + reframed WITHOUT deps, then satisfy hard deps from conda where possible.
$PIP install --no-deps smetana reframed
# reframed hard-imports: pandas numpy scipy sympy python-libsbml (all already in env via conda)
$MAMBA/bin/python -c "import reframed, cobra; print('reframed', reframed.__version__, 'cobra', cobra.__version__)"
$MAMBA/bin/smetana --help 2>&1 | head -15
echo "FIX_ENV DONE"
