#!/bin/bash
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
: "${GTDBTK_REFERENCE:?set GTDBTK_REFERENCE; see analyses-ibex/env.example.sh}"
# Validation: confirm skani runs and produces ANI for a few EQ genomes vs a small GTDB ref slice.
set -uo pipefail
SK=${SKANI:-skani}
WD=${EQ_WORK_DIR}/07_endemicity
GPDIR=${GTDBTK_REFERENCE}/release226/skani
cd $WD

echo "skani: $($SK --version 2>&1 | head -1)"

# Build absolute paths to 2000 reference genomes (a slice) for a quick mechanics test
awk -v base="$GPDIR/" '{print base $2 $1}' $GPDIR/genome_paths.tsv | head -2000 > $WD/scripts/ref_slice2000.txt
echo "ref slice lines: $(wc -l < $WD/scripts/ref_slice2000.txt)"
echo "first ref exists? $(head -1 $WD/scripts/ref_slice2000.txt | xargs -I{} sh -c 'test -f {} && echo YES || echo NO')"

# 5 query genomes
head -5 $WD/scripts/query_paths.txt > $WD/scripts/query_test5.txt
cat $WD/scripts/query_test5.txt

# skani dist: query list vs ref list. -s 80 min ANI screen, --slow off for speed. report best hit per query.
$SK dist --ql $WD/scripts/query_test5.txt --rl $WD/scripts/ref_slice2000.txt \
   -o $WD/results/validate_dist.tsv -t 8 -s 80 --min-af 15 2>$WD/logs/validate_skani.err
echo "=== exit $? ==="
echo "=== output (top hits) ==="
head -20 $WD/results/validate_dist.tsv
echo "=== n result rows ==="
wc -l $WD/results/validate_dist.tsv
echo "=== stderr tail ==="
tail -5 $WD/logs/validate_skani.err
