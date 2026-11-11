#!/bin/bash
# Local steps (R with ape, caper, phylolm, phangorn in R_LIBS; Python >= 3.9), after the cluster results are in ../results.
set -euo pipefail
S=$(cd "$(dirname "$0")" && pwd); B=$(dirname "$S"); PKG=${PKG_ROOT:-$(cd "$B/../.." && pwd)}
cd "$B"
python3 $S/41_lineage_sharing.py --pkg $PKG --out results/lineage
python3 $S/54_replicon_regions.py results $PKG
python3 $S/90_original_methods.py results $PKG            # needs results/phylogeny/original_fasttree.log (copied from IBEX 12_phylo_trait/scripts/fasttree.log)
Rscript $S/11_compare_trees.R $PKG results/phylogeny
python3 $S/12_phylogeny_summary.py results $PKG
T=$PKG/analyses-ibex/12_phylo_trait/aquatic_bac120.tree; D=$PKG/provenance/review-loop/05-revision-round2/reproduction/trait_table.tsv; P=$PKG/analyses-ibex/12_phylo_trait/trait_table.tsv
bash $S/20_regression_variant.sh results/regression/shipped_tree $T $D $P
for v in rebuilt_lg_gamma rebuilt_wag_cat; do bash $S/20_regression_variant.sh results/regression/$v results/phylogeny/$v.tree $D $P; done
bash $S/22_seed_ranges.sh results/regression/seeds_shipped_tree $T $P 50
bash $S/22_seed_ranges.sh results/regression/seeds_rebuilt_wag_cat results/phylogeny/rebuilt_wag_cat.tree $P 20
python3 $S/23_regression_summary.py results
python3 $S/build_quantities.py
python3 check_reproduction.py --run-r
