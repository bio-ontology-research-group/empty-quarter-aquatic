#!/bin/bash
# Foldseek 10.941cd33 search of the ProstT5 query DB against AFDB50 (Alphafold/UniProt50-minimal),
# default search parameters, then tabular export. The archived filter (>60% identity, >80% query
# coverage, top-1 target) is applied afterwards in 26_struct_compare.py.
#SBATCH --job-name=C_fs_search
#SBATCH --partition=batch
#SBATCH --cpus-per-task=32
#SBATCH --mem=200G
#SBATCH --time=24:00:00
#SBATCH --output=logs/fs_search_%j.out
set -euo pipefail
: "${C_WORK:?set C_WORK, see reproduction/env.example.sh}"; : "${FOLDSEEK_BIN:?set FOLDSEEK_BIN, see reproduction/env.example.sh}"; : "${AFDB50_DB:?set AFDB50_DB, see reproduction/env.example.sh}"
O=$C_WORK/struct
export TMPDIR=$C_WORK/tmp/fs_search_$SLURM_JOB_ID
mkdir -p "$TMPDIR" "$O/search"
"$FOLDSEEK_BIN" version
"$FOLDSEEK_BIN" search "${QDB:-$O/qdb_cpu/sample}" "$AFDB50_DB" "$O/search/aln" "$TMPDIR" --threads 32 --split-memory-limit 140G
"$FOLDSEEK_BIN" convertalis "${QDB:-$O/qdb_cpu/sample}" "$AFDB50_DB" "$O/search/aln" "$O/search/hits.tsv" \
  --format-output "query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,qcov,tcov,qlen,tlen"
wc -l "$O/search/hits.tsv"
rm -rf "$TMPDIR"
