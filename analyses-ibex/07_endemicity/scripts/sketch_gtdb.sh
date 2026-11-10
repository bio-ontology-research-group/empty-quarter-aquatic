#!/bin/bash
# Stage 1a: build a skani sketch database of all GTDB r226 species-rep genomes (143,614).
# Done once; reused by skani search for the 211 queries.
set -uo pipefail
SK=/ibex/sw/rl9c/gtdb-tk/2.5.2/rl9.4_conda3/Miniconda3/envs/gtdbtk_v2.5.2/bin/skani
WD=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/07_endemicity
GPDIR=/ibex/reference/KSL/gtdb-tk/release226/skani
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
