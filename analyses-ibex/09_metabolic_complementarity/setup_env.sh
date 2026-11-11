#!/bin/bash
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
# Install micromamba in scratch and build the SMETANA metabolism env
set -e
ROOT=${EQ_WORK_DIR}/09_metabolic_complementarity
MAMBA_ROOT=$ROOT/micromamba
mkdir -p $MAMBA_ROOT
cd $MAMBA_ROOT
if [ ! -x $MAMBA_ROOT/bin/micromamba ]; then
  echo "Downloading micromamba..."
  curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xvj bin/micromamba
fi
export MAMBA_ROOT_PREFIX=$MAMBA_ROOT
MM=$MAMBA_ROOT/bin/micromamba
$MM --version
# Build env from yml
$MM create -y -p $MAMBA_ROOT/envs/metabolism -c conda-forge -c bioconda \
  python=3.10 pip cobra python-libsbml networkx pandas numpy scipy \
  glpk swiglpk optlang
echo "=== pip install smetana ==="
$MAMBA_ROOT/envs/metabolism/bin/pip install smetana
echo "=== verify ==="
$MAMBA_ROOT/envs/metabolism/bin/smetana --help 2>&1 | head -20
$MAMBA_ROOT/envs/metabolism/bin/python -c "import reframed, cobra; print('reframed', reframed.__version__, 'cobra', cobra.__version__)"
