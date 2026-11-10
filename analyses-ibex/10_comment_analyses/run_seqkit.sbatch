#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --job-name=aq_seqkit
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/10_comment_analyses/seqkit_%j.log

set -euo pipefail
module load seqkit/2.10.1
W=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/10_comment_analyses
CW=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/00_crosswalk/crosswalk.tsv
B=/ibex/scratch/projects/c2014/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025
WGSDIR=$B/WGS_assembly_data_final/assembly_fasta
MAGDIR=$B/EQ_MAG_TN_updated/MAG_assembly_fasta
cd $W

echo -e "catalog_key\tsource\tsite\tassembly_path" > assembly_paths.tsv
tail -n +2 $CW | while IFS=$'\t' read -r ck genome source site rest; do
  if [ "$source" = "WGS" ]; then ap=$WGSDIR/${ck}.fasta; else ap=$MAGDIR/${ck}.fasta; fi
  echo -e "${ck}\t${source}\t${site}\t${ap}" >> assembly_paths.tsv
  if [ ! -f "$ap" ]; then echo "MISSING_ASM $ck $ap" >> missing_asm.txt; fi
done

# header
echo -e "catalog_key\tsource\tsite\tnum_seqs\tsum_len\tmin_len\tmax_len\tN50\tGC" > seqstats.tsv
tail -n +2 assembly_paths.tsv | while IFS=$'\t' read -r ck source site ap; do
  if [ ! -f "$ap" ]; then continue; fi
  # seqkit stats -a -T tab output; parse needed fields by header position
  line=$(seqkit stats -a -T "$ap" | tail -n +2)
  # columns: file format type num_seqs sum_len min_len avg_len max_len Q1 Q2 Q3 sum_gap N50 N50_num Q20 Q30 AvgQual GC(%) ...
  ns=$(echo "$line" | cut -f4); sl=$(echo "$line" | cut -f5); mn=$(echo "$line" | cut -f6); mx=$(echo "$line" | cut -f8); n50=$(echo "$line" | cut -f13); gc=$(echo "$line" | cut -f18)
  echo -e "${ck}\t${source}\t${site}\t${ns}\t${sl}\t${mn}\t${mx}\t${n50}\t${gc}" >> seqstats.tsv
done
echo SEQKIT_DONE
wc -l seqstats.tsv
# show seqkit header for verification
seqkit stats -a -T $(tail -n +2 assembly_paths.tsv | head -1 | cut -f4) | head -1
