#!/bin/bash
#SBATCH --job-name=reproA_drep
#SBATCH --partition=batch
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=120G
# dRep 3.6.2 dereplicate with the parameters of the original run (analyses-ibex/00_crosswalk/
# drep_reconcile/03_drep_run211.sbatch and Methods): primary Mash 90% ANI, secondary ANImf 95% ANI,
# minimum aligned fraction 30%, CheckM2 completeness >= 50 and contamination <= 10.
# genomeInfo comes from the CheckM2 re-run (02_checkm2.sbatch), not from the original table.
set -euo pipefail
: "${REPRO_A_WORK:?set REPRO_A_WORK, see reproduction/env.example.sh}"; : "${CONDA_ROOT:?set CONDA_ROOT, see reproduction/env.example.sh}"
QR=$REPRO_A_WORK/tables/checkm2_quality_report.tsv
[ -s "$QR" ] || { echo "missing $QR (run 02_checkm2 first)"; exit 1; }
GI=$REPRO_A_WORK/drep_genomeInfo.csv
echo "genome,completeness,contamination" > "$GI"
awk -F'\t' 'NR>1{printf "%s.fa,%s,%s\n",$1,$2,$3}' "$QR" >> "$GI"
source "$CONDA_ROOT/etc/profile.d/conda.sh"
conda activate drep
python -c 'import importlib.metadata as m; print("dRep", m.version("drep"))'
BIGTMP=$REPRO_A_WORK/tmp_drep; mkdir -p "$BIGTMP"
# Python multiprocessing puts AF_UNIX sockets in TMPDIR; the work path exceeds the 107-byte socket
# limit, so TMPDIR points to a short per-job directory (SHORT_TMP_ROOT, default $HOME/.rtmp).
# The tools also pass --tmpdir to Python's tempfile, so the short path is a symlink to the work-dir
# scratch area: sockets get a short path, data still lands on scratch.
mkdir -p "${SHORT_TMP_ROOT:-$HOME/.rtmp}"
export TMPDIR=${SHORT_TMP_ROOT:-$HOME/.rtmp}/d${SLURM_JOB_ID:-$$}; ln -sfn "$BIGTMP" "$TMPDIR"; trap 'rm -f "$TMPDIR"' EXIT
rm -rf "$REPRO_A_WORK/drep"
dRep dereplicate "$REPRO_A_WORK/drep" -g "$REPRO_A_WORK"/genomes/*.fa -p "${SLURM_CPUS_PER_TASK:-32}" \
  --S_algorithm ANImf -pa 0.9 -sa 0.95 -nc 0.30 -comp 50 -con 10 --genomeInfo "$GI"
for t in Cdb Wdb Bdb Ndb Widb; do
  [ -f "$REPRO_A_WORK/drep/data_tables/$t.csv" ] && cp "$REPRO_A_WORK/drep/data_tables/$t.csv" "$REPRO_A_WORK/tables/drep_$t.csv"
done
echo "secondary clusters: $(tail -n +2 "$REPRO_A_WORK/tables/drep_Cdb.csv" | cut -d, -f2 | sort -u | wc -l)"
echo DREP_DONE
