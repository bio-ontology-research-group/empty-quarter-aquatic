#!/bin/bash
#SBATCH --job-name=reproA_collect
#SBATCH --partition=batch
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
# Collect the per-genome outputs into compact tables (collect_results.py), build the marker and
# trait tables (build_trait_table.py) and publish them to $REPRO_SHARED/A_genomes for parts B and C.
# Can be re-run at any time; tables of steps that have not finished are simply absent.
set -euo pipefail
: "${REPRO_A_WORK:?set REPRO_A_WORK, see reproduction/env.example.sh}"; : "${REPRO_SHARED:?set REPRO_SHARED, see reproduction/env.example.sh}"
SCRIPTS=${SCRIPTS:-$REPRO_A_WORK/scripts}
OUT=$REPRO_A_WORK/results_collected
python3 "$SCRIPTS/collect_results.py" "$REPRO_A_WORK" "$OUT" "${PROTEIN_DIR:-$PKG_ROOT/data/proteins}"
python3 "$SCRIPTS/build_trait_table.py" "$OUT" "$PKG_ROOT"
mkdir -p "$REPRO_SHARED/A_genomes"
cp "$OUT"/* "$REPRO_SHARED/A_genomes/"
# annotation pointers for the other parts (bulky files stay in the work directory)
{ echo -e "kind\tpath"
  echo -e "prodigal_faa\t$REPRO_A_WORK/genes/faa/<catalog_key>.faa"
  echo -e "prodigal_gff\t$REPRO_A_WORK/genes/gff/<catalog_key>.gff"
  echo -e "prodigal_ffn\t$REPRO_A_WORK/genes/ffn/<catalog_key>.ffn"
  echo -e "kofamscan_detail\t$REPRO_A_WORK/kofam/<catalog_key>.kofam.tsv.gz"
  echo -e "prokka\t$REPRO_A_WORK/prokka/<catalog_key>/<catalog_key>.{gff,faa,gbk}"
  echo -e "barrnap\t$REPRO_A_WORK/genes/rrna/<catalog_key>.gff"
  echo -e "gtdbtk\t$REPRO_A_WORK/gtdbtk"
  echo -e "drep\t$REPRO_A_WORK/drep"
  echo -e "checkm2\t$REPRO_A_WORK/checkm2"; } > "$REPRO_SHARED/A_genomes/ANNOTATION_PATHS.tsv"
ls -la "$REPRO_SHARED/A_genomes"
