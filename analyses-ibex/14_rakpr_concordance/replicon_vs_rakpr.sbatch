#!/bin/bash
#SBATCH --job-name=aqrep
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=%x-%j.out
# Align the Flye replicon contigs analysed in the aquatic paper to the hifiasm
# assemblies of the same isolates deposited by RAK-PR.
set -euo pipefail
module load minimap2 samtools/1.16.1
W=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/reproducibility/package-20261110
A=/ibex/project/c2014/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/WGS_assembly_data_final/assembly_fasta
I=/ibex/scratch/projects/c2014/EmptyQuarter_Data/processed/sequencing-results/isolates/site60
cd $W; mkdir -p replicon; cd replicon
minimap2 --version > minimap2.version
samtools faidx $A/41_MR60-2.fasta contig_3 > MR60-2_contig_3.fa
samtools faidx $A/14_MR60-28.fasta contig_1 > MR60-28_contig_1.fa
minimap2 -x asm5 -c $I/MR60-2/assembly/MR60-2_assembly.fa MR60-2_contig_3.fa > MR60-2_contig_3_vs_rakpr.paf
minimap2 -x asm5 -c $I/MR60-28/assembly/MR60-28_assembly.fa MR60-28_contig_1.fa > MR60-28_contig_1_vs_rakpr.paf
cut -f1-12 *.paf
