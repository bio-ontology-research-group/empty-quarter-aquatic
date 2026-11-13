#!/bin/bash
# antiSMASH 8.0.2 on the 211 catalogue assemblies (one exclusive node, genomes in parallel).
#   sbatch --account=<account> --export=ALL,AQ_ROOT=...,AQ_WORK=... 10_antismash.sbatch
#SBATCH --job-name=aqE_antismash
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --time=12:00:00
#SBATCH --output=logs/antismash_%j.out
set -euo pipefail
: "${AQ_ROOT:?set AQ_ROOT, see reproduction/env.example.sh}"; : "${AQ_WORK:?set AQ_WORK, see reproduction/env.example.sh}"
module load singularity
O=$AQ_WORK/E_bgc/antismash; mkdir -p "$O/fasta" "$O/out" "$O/regions" "$O/json"
# The image regenerates bgc_seeds.hmm on first use and its file system is read-only: bind a writable copy
# of the profile directory, prepared once with
#   singularity exec -B $AQ_ROOT IMAGE cp -r $HMM_IN_IMAGE $AQ_ROOT/sw/antismash_hmm_data
#   singularity exec -B $AQ_ROOT -B $AQ_ROOT/sw/antismash_hmm_data:$HMM_IN_IMAGE IMAGE antismash --check-prereqs
HMM_IN_IMAGE=/usr/local/lib/python3.11/dist-packages/antismash/detection/hmm_detection/data
export O AQ_ROOT AQ_WORK HMM_IN_IMAGE
run_one(){
  k=$1
  [ -s "$O/json/$k.json.gz" ] && return 0
  gzip -dc "$AQ_ROOT/inputs/genomes/$k.fa.gz" > "$O/fasta/$k.fna"
  rm -rf "$O/out/$k"
  singularity exec -B "$AQ_ROOT,$AQ_WORK" -B "$AQ_ROOT/sw/antismash_hmm_data:$HMM_IN_IMAGE" "$AQ_ROOT/sw/images/antismash_8.0.2.sif" antismash --cpus 8 --genefinding-tool prodigal \
     --cb-general --cb-knownclusters --cb-subclusters --asf --pfam2go --output-dir "$O/out/$k" --output-basename "$k" "$O/fasta/$k.fna" > "$O/out/$k.log" 2>&1 || { echo "FAIL $k"; return 0; }
  mkdir -p "$O/regions/$k"
  cp "$O/out/$k"/*.region*.gbk "$O/regions/$k/" 2>/dev/null || true
  gzip -c "$O/out/$k/$k.json" > "$O/json/$k.json.gz"
  rm -rf "$O/out/$k" "$O/fasta/$k.fna"      # keep the file count low
  echo "OK $k $(ls "$O/regions/$k" | wc -l) regions"
}
export -f run_one
awk -F'\t' 'NR>1{print $1}' "$AQ_ROOT/inputs/genome_files.tsv" | xargs -P 22 -I{} bash -c 'run_one {}'
echo "genomes with json: $(ls "$O/json" | wc -l); region files: $(find "$O/regions" -name '*.gbk' | wc -l)"
