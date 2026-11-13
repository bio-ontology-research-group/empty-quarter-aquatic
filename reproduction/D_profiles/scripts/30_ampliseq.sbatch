#!/bin/bash
# nf-core/ampliseq 2.14.0 on the eight 16S rRNA V3-V4 amplicon libraries, DADA2 taxonomy against the
# SBDI Sativa-curated GTDB database R10-RS226-1. Runs offline on one node (local executor).
# Prepared beforehand on a node with internet access:
#   nf-core pipelines download ampliseq -r 2.14.0 --container-system singularity   -> $AQ_ROOT/db/ampliseq
#   NXF_PLUGINS_DIR=$AQ_ROOT/db/ampliseq/plugins nextflow plugin install nf-schema@2.2.0
#   the two SBDI-GTDB files (doi:10.17044/scilifelab.14869077.v9)                   -> $AQ_ROOT/db/sbdi-gtdb
#SBATCH --job-name=aqD_ampliseq
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --time=24:00:00
#SBATCH --output=logs/ampliseq_%j.out
set -euo pipefail
: "${AQ_ROOT:?set AQ_ROOT, see reproduction/env.example.sh}"; : "${AQ_WORK:?set AQ_WORK, see reproduction/env.example.sh}"
module load singularity nextflow
W=$AQ_WORK/D_profiles/ampliseq; mkdir -p "$W"; cd "$W"
export NXF_OFFLINE=true NXF_PLUGINS_DIR=$AQ_ROOT/db/ampliseq/plugins NXF_HOME=$W/.nextflow_home NXF_SINGULARITY_CACHEDIR=${AQ_NXF_IMAGES:-$AQ_ROOT/db/ampliseq/nf-core-ampliseq_2.14.0/singularity-images}
export SINGULARITY_CACHEDIR=$W/.singularity NXF_TEMP=$W/tmp TMPDIR=$W/tmp; mkdir -p "$TMPDIR"
# reference files in the layout expected by --dada_ref_tax_custom
mkdir -p ref
for f in "$AQ_ROOT"/db/sbdi-gtdb/*.gz; do
  if [ "$(set +o pipefail; gunzip -c "$f" 2>/dev/null | head -n 1 | grep -c '>.*;.*;.*;.*;.*')" -eq 1 ]; then gunzip -c "$f" > ref/assignTaxonomy.fna; else gunzip -c "$f" > ref/addSpecies.fna; fi
done
printf 'sampleID\tforwardReads\treverseReads\n' > samplesheet.tsv
for r1 in "$AQ_ROOT"/inputs/amplicon/*_R1_001.fastq.gz; do
  s=$(basename "$r1" | sed -E 's/^M-25-[0-9]+_//; s/_SU[0-9]+-SU[0-9]+_L002_R1_001.fastq.gz$//; s/-/_/g'); printf 'S%s\t%s\t%s\n' "$s" "$r1" "${r1/_R1_001/_R2_001}" >> samplesheet.tsv
done
cat samplesheet.tsv
cat > local.config <<EOF
process { executor = 'local'; resourceLimits = [ cpus: 96, memory: 300.GB, time: 23.h ] }
executor { cpus = 190; memory = '340 GB' }
singularity { enabled = true; autoMounts = true; runOptions = '-B $AQ_ROOT,$AQ_WORK' }
EOF
nextflow run "$AQ_ROOT/db/ampliseq/nf-core-ampliseq_2.14.0/2_14_0" -profile singularity -c local.config -resume \
  --input samplesheet.tsv --outdir results \
  --FW_primer CCTACGGGNGGCWGCAG --RV_primer GACTACHVGGGTATCTAATCC --illumina_novaseq \
  --dada_ref_tax_custom "$W/ref/assignTaxonomy.fna" --dada_ref_tax_custom_sp "$W/ref/addSpecies.fna" \
  --dada_assign_taxlevels "Domain,Kingdom,Phylum,Class,Order,Family,Genus,Species" \
  --skip_qiime --skip_barrnap --skip_tse --dada_assign_chunksize 20000 --ignore_failed_trimming > nextflow.out 2>&1 || { tail -40 nextflow.out; exit 1; }
tail -15 nextflow.out; ls results results/dada2
