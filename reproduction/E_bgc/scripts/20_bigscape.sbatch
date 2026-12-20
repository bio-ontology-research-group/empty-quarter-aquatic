#!/bin/bash
# BiG-SCAPE 2.0.0 on all 1,538 antiSMASH regions (mix bin, cutoff 0.30), with the command of the original run
# of 4 December 2025 and Pfam-A release 32.0 (the Ibex shared reference file, md5 of Pfam-A.hmm.gz
# 1456545a3f37eb25fa40225cb378a415).
#SBATCH --job-name=aqE_bigscape
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=12:00:00
#SBATCH --output=logs/bigscape_%j.out
set -euo pipefail
: "${AQ_WORK:?set AQ_WORK, see reproduction/env.example.sh}"
PFAM=${PFAM_A_HMM:-/ibex/reference/KSL/Pfam/Pfam-A.hmm}     # Pfam-A 32.0, pressed with hmmpress
module load big-scape/2.0.0
W=$AQ_WORK/E_bgc/bigscape2; mkdir -p "$W"; cd "$W"
rm -rf Bigscape_input_gbk big-scape_output; mkdir Bigscape_input_gbk
# antiSMASH region files repeat their names across genomes: prefix the genome key
for d in "$AQ_WORK"/E_bgc/antismash/regions/*/; do g=$(basename "$d"); for f in "$d"*.region*.gbk; do cp "$f" "Bigscape_input_gbk/${g}__$(basename "$f")"; done; done
echo "input regions: $(ls Bigscape_input_gbk | wc -l)"
bigscape.py cluster -i Bigscape_input_gbk -o big-scape_output --include_singletons --mix --alignment_mode auto \
  --gcf_cutoffs 0.3,0.5,0.8 -p "$PFAM" -c "${SLURM_CPUS_PER_TASK:-32}"
ls big-scape_output/output_files/*_c0.3/mix/
