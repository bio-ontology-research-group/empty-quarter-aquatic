#!/bin/bash
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"
: "${GTDBTK_REFERENCE:?set GTDBTK_REFERENCE; see analyses-ibex/env.example.sh}"
# Stage 1a: build a skani sketch database of all GTDB r226 species-rep genomes (143,614).
# Done once; reused by skani search for the 211 queries.
set -uo pipefail
SK=${SKANI:-skani}
WD=${EQ_WORK_DIR}/07_endemicity
GPDIR=${GTDBTK_REFERENCE}/release226/skani
DB=$WD/gtdb226_skani_db

# absolute paths to all reference genome fastas
awk -v base="$GPDIR/" '{print base $2 $1}' $GPDIR/genome_paths.tsv > $WD/scripts/gtdb226_ref_paths.txt
echo "ref genomes: $(wc -l < $WD/scripts/gtdb226_ref_paths.txt)"

# skani sketch refuses to write into a pre-existing directory; remove if present.
rm -rf $DB
# skani sketch with default genome ANI params (c=125, m=1000). -t threads.
$SK sketch -l $WD/scripts/gtdb226_ref_paths.txt -o $DB -t ${SLURM_CPUS_PER_TASK:-32}
echo "=== sketch exit $? ==="
ls $DB | head
echo "sketched files: $(ls $DB/*.sketch 2>/dev/null | wc -l)"
du -sh $DB
