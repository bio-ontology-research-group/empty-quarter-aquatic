#!/bin/bash
# ProstT5 3Di prediction and Foldseek search against AFDB50 for a block of representative chunks.
# One array task handles every NTASK-th chunk:  sbatch --array=0-$((NTASK-1)) --export=ALL,NTASK=40,...
#SBATCH --job-name=aqF_struct
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --time=24:00:00
#SBATCH --output=logs/struct_%A_%a.out
set -euo pipefail
: "${AQ_ROOT:?set AQ_ROOT, see reproduction/env.example.sh}"; : "${AQ_WORK:?set AQ_WORK, see reproduction/env.example.sh}"; : "${NTASK:?set NTASK}"
module load singularity
FS="singularity exec -B $AQ_ROOT,$AQ_WORK $AQ_ROOT/sw/images/foldseek_10.941cd33.sif foldseek"
O=$AQ_WORK/F_structure; cd "$O"; mkdir -p qdb aln hits
N=${SLURM_CPUS_ON_NODE:-192}; PAR=${PROSTT5_PARALLEL:-8}
mapfile -t ALL < <(ls chunks/*.faa | sort)
MINE=(); for i in "${!ALL[@]}"; do [ $((i % NTASK)) -eq "${SLURM_ARRAY_TASK_ID:-0}" ] && MINE+=("${ALL[$i]}"); done
[ -n "${CHUNK_LIMIT:-}" ] && MINE=("${MINE[@]:0:$CHUNK_LIMIT}")
echo "chunks for this task: ${#MINE[@]}"
export FS AQ_ROOT O N PAR
p5(){ c=$(basename "$1" .faa); [ -s "qdb/$c.done" ] && return 0; s=$(date +%s)
  $FS createdb "$1" "qdb/$c" --prostt5-model "$AQ_ROOT/db/prostt5/weights" --threads $((N/PAR)) > "qdb/$c.log" 2>&1 && echo "$(( $(date +%s)-s ))" > "qdb/$c.done" || echo "FAIL prostt5 $c"; }
export -f p5
printf '%s\n' "${MINE[@]}" | xargs -P $PAR -I{} bash -c 'p5 {}'
for f in "${MINE[@]}"; do c=$(basename "$f" .faa)
  [ -s "hits/$c.m8.gz" ] && continue
  [ -s "qdb/$c.done" ] || { echo "skip $c"; continue; }
  T=$O/tmp/fs_$c; rm -rf "$T" "aln/$c"*; mkdir -p "$T"
  $FS search "qdb/$c" "$AQ_ROOT/db/afdb50/afdb50" "aln/$c" "$T" --threads $N > "aln/$c.log" 2>&1 || { echo "FAIL search $c"; continue; }
  $FS convertalis "qdb/$c" "$AQ_ROOT/db/afdb50/afdb50" "aln/$c" "hits/$c.m8" --threads $N \
     --format-output "query,target,fident,alnlen,qstart,qend,qlen,tstart,tend,tlen,evalue,bits,qcov,tcov" >> "aln/$c.log" 2>&1
  gzip -f "hits/$c.m8"; rm -rf "$T" "aln/$c" "aln/$c".[0-9]* "aln/$c.dbtype" "aln/$c.index"
  echo "OK $c $(zcat hits/$c.m8.gz | cut -f1 | sort -u | wc -l) queries with hits"
done
