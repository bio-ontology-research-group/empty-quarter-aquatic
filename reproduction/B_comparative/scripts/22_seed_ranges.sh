#!/bin/bash
# Range of the permutation- and polytomy-dependent Table 4 statistics over seeds.
# phylo_stats2.R sets no seed: caper::phylo.d draws 1,000 permutations and ape::multi2di resolves the
# polytomies of the FastTree tree at random, so D, P_Brownian and (slightly) the primary phyloglm values
# change from run to run. This runs 21_phylo_stats.R with seeds 1..N and writes min / median / max.
# Usage: 22_seed_ranges.sh OUTDIR TREE PRIMARY_TRAIT_TABLE [N=50]   (R_LIBS must hold ape, caper, phylolm, phangorn)
set -euo pipefail
OUT=$1; TREE=$2; PRIM=$3; N=${4:-50}
S=$(cd "$(dirname "$0")" && pwd)
mkdir -p $OUT
for s in $(seq 1 $N); do
  d=$OUT/seed_$s; mkdir -p $d
  cp "$TREE" $d/aquatic_bac120.tree; cp "$PRIM" $d/trait_table.tsv
  Rscript $S/21_phylo_stats.R $d aquatic_bac120.tree $s > $d/run.log 2>&1 || true
done
python3 - "$OUT" <<'PY'
import csv, glob, os, statistics, sys
out = sys.argv[1]; vals = {}
for f in glob.glob(os.path.join(out, "seed_*", "stats_results.tsv")):
    for r in csv.DictReader(open(f), delimiter="\t"):
        for c in ("D", "D_p_random", "D_p_brownian", "glm_p", "phyloglm_coef", "phyloglm_p"):
            try: x = float(r[c])
            except ValueError: continue
            vals.setdefault((r["trait"], c), []).append(x)
with open(os.path.join(out, "seed_ranges.tsv"), "w") as fh:
    fh.write("trait\tstatistic\tn_runs\tmin\tmedian\tmax\n")
    for (t, c), v in sorted(vals.items()):
        fh.write(f"{t}\t{c}\t{len(v)}\t{min(v):.6g}\t{statistics.median(v):.6g}\t{max(v):.6g}\n")
for f in glob.glob(os.path.join(out, "seed_*")):
    for x in glob.glob(os.path.join(f, "*")):
        if not x.endswith("stats_results.tsv"): os.remove(x)
PY
echo "wrote $OUT/seed_ranges.tsv"
