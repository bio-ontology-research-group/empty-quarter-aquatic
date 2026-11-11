#!/bin/bash
# Re-execute the original pathway-completeness and flux tests (analyze_scavenging.py,
# fba_scav2.py, dem123.py; copies in original_fba/ with only the path constants made
# configurable) on one model set.
#   sbatch 03_fba_rerun.sbatch orig   -> models in $EQ_ORIG_MODELS (shipped models), original manifest
#   sbatch 03_fba_rerun.sbatch reb    -> models in $C_WORK/rebuilt, manifest with MR59-10 under its own key
#   sbatch 03_fba_rerun.sbatch pkg    -> models in $C_WORK/rebuilt_pkgseq (rebuilt against the gapseq-1.4.0 package sequence DB)
# Python: the original cobra-venv (python 3.10, cobrapy 0.31.1, optlang 1.9.1, swiglpk 5.0.13, GLPK).
#SBATCH --job-name=C_fba
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --partition=batch
#SBATCH --output=logs/fba_%x_%j.out
set -euo pipefail
: "${C_WORK:?set C_WORK, see reproduction/env.example.sh}"; : "${EQ_TOOLS:?set EQ_TOOLS, see reproduction/env.example.sh}"; : "${EQ_GENOME_META:?set EQ_GENOME_META, see reproduction/env.example.sh}"
SET=${1:?set 1, see reproduction/env.example.sh}
S=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
[ -d "$S/original_fba" ] || S=$C_WORK/scripts
RUN=$C_WORK/rerun/scav_$SET
mkdir -p "$RUN/metadata" "$RUN/results"
case $SET in
  orig) ln -sfn "${EQ_ORIG_MODELS:?set EQ_ORIG_MODELS, see reproduction/env.example.sh}" "$RUN/gapsmith_models"; MAN=orig;;
  reb)  ln -sfn "$C_WORK/rebuilt" "$RUN/gapsmith_models"; MAN=reb;;
  pkg)  ln -sfn "$C_WORK/rebuilt_pkgseq" "$RUN/gapsmith_models"; MAN=reb;;
esac
cp "$C_WORK/inputs/manifest_$MAN.tsv" "$RUN/metadata/manifest.tsv"
export SCAV_RUN=$RUN TMPDIR=$C_WORK/tmp
PY=${COBRA_PY:-$EQ_TOOLS/cobra-venv/bin/python}
$PY -c "import cobra, optlang, swiglpk, sys; print(sys.version.split()[0], 'cobra', cobra.__version__, 'optlang', optlang.__version__)"
cd "$RUN"
echo "[$(date -Iseconds)] analyze_scavenging"; $PY "$S/original_fba/analyze_scavenging.py" > results/scavenging_report.txt 2> results/analyze.err; echo EXIT=$? >> results/scavenging_report.txt
echo "[$(date -Iseconds)] fba_scav2";          $PY "$S/original_fba/fba_scav2.py"          > results/fba_scav2_report.txt 2> results/fba2.err;    echo EXIT=$? >> results/fba_scav2_report.txt
echo "[$(date -Iseconds)] dem123";             $PY "$S/original_fba/dem123.py"             > results/dem123_report.txt   2> results/dem123.err;  echo EXIT=$? >> results/dem123_report.txt
echo "[$(date -Iseconds)] done"; ls -la results
