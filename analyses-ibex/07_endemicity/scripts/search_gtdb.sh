#!/bin/bash
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
# Stage 1b: query all 211 EQ genomes against the GTDB r226 sketch DB.
# Outputs best-hit ANI per query genome.
set -uo pipefail
SK=${SKANI:-skani}
WD=${EQ_WORK_DIR}/07_endemicity
DB=$WD/gtdb226_skani_db
T=${SLURM_CPUS_PER_TASK:-32}

# skani search: queries vs prebuilt DB. -s 75 = report hits down to 75% ANI (so we can see the
# regional band). --min-af 15 default. Full results, then we pick best hit per query downstream.
$SK search --qi -d $DB $(cat $WD/scripts/query_paths.txt) \
   -o $WD/results/eq_vs_gtdb226.tsv -t $T -s 75 2>$WD/logs/search_gtdb.err
echo "=== search exit $? ==="
echo "result rows: $(wc -l < $WD/results/eq_vs_gtdb226.tsv)"
head -3 $WD/results/eq_vs_gtdb226.tsv
tail -3 $WD/logs/search_gtdb.err
