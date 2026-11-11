#!/bin/bash
# Submit the part-A pipeline with Slurm dependencies. Usage: source reproduction/env.sh; bash run_all.sh
# Order: 01 stage -> {02 CheckM2 -> 04 dRep, 03 GTDB-Tk, 05 genes/markers -> 06 KofamScan, 07 Prokka}
set -euo pipefail
: "${REPRO_A_WORK:?set REPRO_A_WORK, see reproduction/env.example.sh}"
S=$(cd "$(dirname "$0")" && pwd)
export SCRIPTS=${SCRIPTS:-$S}
mkdir -p "$REPRO_A_WORK/logs"
L="$REPRO_A_WORK/logs"
sub() { sbatch --parsable --export=ALL "$@"; }
# STAGE_DEPENDENCY (optional), e.g. afterok:<job of 00_fill_inputs_from_cluster.sbatch>
j1=$(sub ${STAGE_DEPENDENCY:+-d $STAGE_DEPENDENCY} -o "$L/%x_%j.out" "$S/01_stage.sbatch")
j2=$(sub -d afterok:$j1 -o "$L/%x_%j.out" "$S/02_checkm2.sbatch")
j3=$(sub -d afterok:$j1 -o "$L/%x_%j.out" "$S/03_gtdbtk.sbatch")
j4=$(sub -d afterok:$j2 -o "$L/%x_%j.out" "$S/04_drep.sbatch")
j5=$(sub -d afterok:$j1 -o "$L/%x_%A_%a.out" "$S/05_genes_markers.sbatch")
j6=$(sub -d afterok:$j5 -o "$L/%x_%A_%a.out" "$S/06_kofamscan.sbatch")
j7=$(sub -d afterok:$j1 -o "$L/%x_%A_%a.out" "$S/07_prokka.sbatch")
printf 'stage\t%s\ncheckm2\t%s\ngtdbtk\t%s\ndrep\t%s\ngenes\t%s\nkofam\t%s\nprokka\t%s\n' \
  "$j1" "$j2" "$j3" "$j4" "$j5" "$j6" "$j7" | tee -a "$REPRO_A_WORK/jobs.tsv"
