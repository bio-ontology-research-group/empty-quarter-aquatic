#!/bin/bash
#SBATCH --partition=debug
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --job-name=B20_regr
#SBATCH --output=logs/B20_regr_%j.out
# Exact re-execution of fit_traits.R / phylo_stats on the cluster R installation (shipped tree and traits).
# Usage: source reproduction/env.sh; sbatch --chdir=$B_WORK 20_regression_ibex.sbatch
set -euo pipefail
: "${PKG_ROOT:?set PKG_ROOT, see reproduction/env.example.sh}"; : "${B_WORK:?set B_WORK, see reproduction/env.example.sh}"
module load R/4.5.0/gnu-12.2.0
S=$PKG_ROOT/reproduction/B_comparative/scripts; R2=$PKG_ROOT/provenance/review-loop/05-revision-round2/reproduction
bash $S/20_regression_variant.sh $B_WORK/20_regression/shipped_tree_ibex $PKG_ROOT/analyses-ibex/12_phylo_trait/aquatic_bac120.tree $R2/trait_table.tsv $PKG_ROOT/analyses-ibex/12_phylo_trait/trait_table.tsv
diff <(tr -d '\r' < $B_WORK/20_regression/shipped_tree_ibex/fit_traits/diagnostic-tests.tsv) <(tr -d '\r' < $R2/diagnostic-tests.tsv) && echo FIT_TRAITS_IDENTICAL || true
