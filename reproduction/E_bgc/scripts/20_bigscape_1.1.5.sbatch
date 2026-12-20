#!/bin/bash
# BiG-SCAPE 1.1.5 on all antiSMASH regions (--include_singletons --mix --mibig, cutoff 0.30).
#SBATCH --job-name=aqE_bigscape
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --time=24:00:00
#SBATCH --output=logs/bigscape_%j.out
set -euo pipefail
: "${AQ_ROOT:?set AQ_ROOT, see reproduction/env.example.sh}"; : "${AQ_WORK:?set AQ_WORK, see reproduction/env.example.sh}"
module load singularity
W=$AQ_WORK/E_bgc/bigscape; mkdir -p "$W"; cd "$W"
SX="singularity exec -B $AQ_ROOT,$AQ_WORK $AQ_ROOT/sw/images/bigscape_1.1.5.sif"
# writable copies: BiG-SCAPE unpacks its MIBiG reference next to bigscape.py and needs a pressed Pfam
# The MIBiG 3.1 archive is not part of the image; fetch it beforehand on a node with internet access:
#   curl -L -o $AQ_ROOT/db/mibig/MIBiG_3.1_final.zip https://github.com/medema-group/BiG-SCAPE/raw/v1.1.5/Annotated_MIBiG_reference/MIBiG_3.1_final.zip
if [ ! -s app/html_template/index_html ]; then rm -rf app; $SX cp -r /usr/local/lib/python3.7/site-packages/BiG-SCAPE app; fi
mkdir -p app/Annotated_MIBiG_reference; cp -n "$AQ_ROOT/db/mibig/MIBiG_3.1_final.zip" app/Annotated_MIBiG_reference/
if [ ! -s pfam/Pfam-A.hmm.h3i ]; then mkdir -p pfam; gzip -dc "$AQ_ROOT/db/pfam35/Pfam-A.hmm.gz" > pfam/Pfam-A.hmm; $SX hmmpress pfam/Pfam-A.hmm; fi
rm -rf out input; mkdir input
# BiG-SCAPE names a BGC by its file name, and antiSMASH region files repeat across genomes: prefix the genome key
for d in "$AQ_WORK"/E_bgc/antismash/regions/*/; do g=$(basename "$d"); for f in "$d"*.region*.gbk; do cp "$f" "input/${g}__$(basename "$f")"; done; done
echo "input regions: $(ls input | wc -l)"
# ArrowerSVG keeps its domain colour table inside the read-only image; bind a writable file over that path
touch domains_color_file.tsv
SX="singularity exec -B $AQ_ROOT,$AQ_WORK -B $W/domains_color_file.tsv:/usr/local/lib/python3.7/site-packages/domains_color_file.tsv $AQ_ROOT/sw/images/bigscape_1.1.5.sif"
$SX python "$W/app/bigscape.py" -i "$W/input" -o "$W/out" --pfam_dir "$W/pfam" -c ${SLURM_CPUS_ON_NODE:-96} \
   --include_singletons --mix --mibig --cutoffs 0.30 > bigscape.log 2>&1
ls out/network_files/*/mix/ | head
