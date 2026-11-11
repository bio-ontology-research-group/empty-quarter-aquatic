#!/bin/bash
# Run the Table 4 regression on one (tree, trait table) combination.
#   fit_traits.R  : class-adjusted glm P and seeded phyloglm (the shipped diagnostic run,
#                   provenance/review-loop/05-revision-round2/reproduction/fit_traits.R, unchanged copy)
#   21_phylo_stats.R : Fritz-Purvis D, ordinary glm and primary phyloglm (analyses-ibex/12_phylo_trait/scripts/phylo_stats2.R)
# fit_traits.R reads <dir>/trait_table.tsv and <dir>/aquatic_bac120.tree, so both are copied into a fresh directory.
# Usage: 20_regression_variant.sh OUTDIR TREE DIAGNOSTIC_TRAIT_TABLE PRIMARY_TRAIT_TABLE
#   (R_LIBS must hold ape, caper, phylolm, phangorn)
set -euo pipefail
OUT=$1; TREE=$2; DIAG=$3; PRIM=$4
S=$(cd "$(dirname "$0")" && pwd)
mkdir -p $OUT/fit_traits $OUT/phylo_stats
cp "$TREE" $OUT/fit_traits/aquatic_bac120.tree; cp "$DIAG" $OUT/fit_traits/trait_table.tsv
cp "$TREE" $OUT/phylo_stats/aquatic_bac120.tree; cp "$PRIM" $OUT/phylo_stats/trait_table.tsv
Rscript $S/fit_traits.R $OUT/fit_traits > $OUT/fit_traits/run.log 2>&1
Rscript $S/21_phylo_stats.R $OUT/phylo_stats aquatic_bac120.tree 20261012 > $OUT/phylo_stats/run.log 2>&1
rm -f $OUT/fit_traits/*.rds
echo "done $OUT"
