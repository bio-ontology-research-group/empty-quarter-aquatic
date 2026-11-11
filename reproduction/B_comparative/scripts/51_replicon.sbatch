#!/bin/bash
#SBATCH --partition=batch
#SBATCH --job-name=B51_repl
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/B51_repl_%j.out
# The ~234-kb RuBisCO / hydrogenase replicon of MR60-2 (contig_3), MR60-28 (contig_1) and
# EQ60_MAG03 (ctg1401), and the 20.7-kb EQ60_MAG40 contig ctg8311, from the staged package assemblies.
#   1. extract the contigs; pairwise minimap2 -x asm5 -c alignments (collinearity, identity,
#      circular-permutation offset);
#   2. Prokka 1.14.6 on each contig (gene order of the CBB operon and the hydrogenase region);
#   3. KofamScan 1.0a (KOFAM_PROFILES = directory of per-KO .hmm files, KOFAM_KOLIST = ko_list; adaptive thresholds) on the package proteins of each contig;
#      reciprocal best hits (MMseqs2 easy-rbh) between the contigs' package proteins;
#   4. read depth: minimap2 -ax map-ont of each isolate's reads (READS_MR60_2, READS_MR60_28) to its Flye
#      assembly and of the 60-WR1 enrichment reads (READS_60WR1) to the EQ60_MAG03 bin; samtools coverage;
#   5. circularity: reads spanning the end-to-start junction of each replicon (junction construct =
#      last 5 kb + first 5 kb; a read counts if its primary alignment covers >= 1 kb on both sides);
#   6. RAK-PR containment: minimap2 -x asm5 -c of the two isolate replicons against the hifiasm assemblies
#      (RAKPR_MR60_2, RAKPR_MR60_28), as in analyses-ibex/14_rakpr_concordance/replicon_vs_rakpr.sbatch.
# Read and RAK-PR assembly paths are not in the package; pass them as environment variables.
# Usage: source reproduction/env.sh; READS_MR60_2=... READS_MR60_28=... READS_60WR1=... RAKPR_MR60_2=... RAKPR_MR60_28=... \
#        KOFAM_PROFILES=... KOFAM_KOLIST=... sbatch --chdir=$B_WORK 51_replicon.sbatch
set -euo pipefail
: "${B_WORK:?set B_WORK, see reproduction/env.example.sh}"
W=$B_WORK/51_replicon; mkdir -p $W $B_WORK/tmp; export TMPDIR=$B_WORK/tmp; cd $W
module load samtools/1.16.1 minimap2/2.31
IN=$B_WORK/inputs/genomes; PR=$B_WORK/inputs/proteins
declare -A KEY=([MR60-2]=41_MR60-2 [MR60-28]=14_MR60-28 [EQ60_MAG03]=METAMDBG-CONCOCT-60-WR1_4 [EQ60_MAG40]=METAMDBG-MaxBin2-60-BF1.006)
declare -A CTG=([MR60-2]=contig_3 [MR60-28]=contig_1 [EQ60_MAG03]=ctg1401 [EQ60_MAG40]=ctg8311)
{ minimap2 --version; samtools --version | head -1; } > versions.txt
for g in MR60-2 MR60-28 EQ60_MAG03 EQ60_MAG40; do
  samtools faidx $IN/${KEY[$g]}.fna
  samtools faidx $IN/${KEY[$g]}.fna ${CTG[$g]} | sed "1s/.*/>${g}_${CTG[$g]}/" > $g.fa
  # package proteins on the contig (Prodigal ids <contig>_<n>)
  awk -v c="${CTG[$g]}" 'BEGIN{p=0} /^>/{split(substr($1,2),a,"_"); id=substr($1,2); sub(/_[0-9]+$/,"",id); p=(id==c)} p' $PR/${KEY[$g]}.faa \
    | sed "s/^>/>${g}|/" > $g.faa
done
cut -f1,2 *.fa.fai 2>/dev/null > /dev/null || true
for g in MR60-2 MR60-28 EQ60_MAG03 EQ60_MAG40; do echo -e "$g\t$(grep -v '>' $g.fa | tr -d '\n' | wc -c)\t$(grep -c '>' $g.faa)"; done > contig_lengths_orfs.tsv

# 1. pairwise alignments
for a in MR60-2 MR60-28 EQ60_MAG03; do for b in MR60-2 MR60-28 EQ60_MAG03 EQ60_MAG40; do
  [ $a = $b ] && continue
  minimap2 -x asm5 -c --cs $a.fa $b.fa > aln_${b}_vs_${a}.paf 2>/dev/null
done; done

# 2. Prokka
module load prokka/1.14.6
for g in MR60-2 MR60-28 EQ60_MAG03 EQ60_MAG40; do
  [ -s prokka_$g/$g.gff ] || prokka --cpus 8 --kingdom Bacteria --force --outdir prokka_$g --prefix $g --locustag ${g//[-_]/} $g.fa > prokka_$g.log 2>&1
done
module unload prokka/1.14.6

# 3. KOfam and reciprocal best hits
module load kofamscan/1.0a
cat MR60-2.faa MR60-28.faa EQ60_MAG03.faa EQ60_MAG40.faa > replicon_proteins.faa
if [ -n "${KOFAM_PROFILES:-}" ]; then
  exec_annotation -p $KOFAM_PROFILES -k $KOFAM_KOLIST --cpu $SLURM_CPUS_PER_TASK -f detail-tsv --tmp-dir $TMPDIR/kofam_$$ \
    -o kofam_replicon.tsv replicon_proteins.faa
else
  exec_annotation --cpu $SLURM_CPUS_PER_TASK -f detail-tsv --tmp-dir $TMPDIR/kofam_$$ -o kofam_replicon.tsv replicon_proteins.faa
fi
module unload kofamscan/1.0a
module load mmseqs2/14.7e284
for p in "MR60-2 MR60-28" "MR60-2 EQ60_MAG03" "MR60-28 EQ60_MAG03"; do set -- $p
  mmseqs easy-rbh $1.faa $2.faa rbh_${1}_${2}.tsv $TMPDIR/rbh_$$ --threads $SLURM_CPUS_PER_TASK > /dev/null 2>&1
done
module unload mmseqs2/14.7e284

# 4./5. read depth and junction-spanning reads
for g in MR60-2 MR60-28 EQ60_MAG03; do
  python3 - $g.fa junction_$g.fa <<'PY'
import sys
name, seq = None, []
for l in open(sys.argv[1]):
    if l.startswith('>'): name = l[1:].strip()
    else: seq.append(l.strip())
s = ''.join(seq)
open(sys.argv[2], 'w').write(f'>{name}_junction\n{s[-5000:]}{s[:5000]}\n')
PY
done
map_reads() {  # name reads reference
  local g=$1 reads=$2 ref=$3
  [ -s "$reads" ] || { echo "no reads for $g"; return 0; }
  minimap2 -t $SLURM_CPUS_PER_TASK -ax map-ont $ref $reads 2>/dev/null | samtools sort -@4 -o depth_$g.bam
  samtools index depth_$g.bam
  samtools coverage depth_$g.bam > coverage_$g.tsv
  minimap2 -t $SLURM_CPUS_PER_TASK -c -x map-ont --secondary=no junction_$g.fa $reads 2>/dev/null \
    | awk -F'\t' '$8 <= 4000 && $9 >= 6000' | cut -f1 | sort -u | wc -l > junction_reads_$g.txt
}
map_reads MR60-2 "${READS_MR60_2:-}" $IN/${KEY[MR60-2]}.fna
map_reads MR60-28 "${READS_MR60_28:-}" $IN/${KEY[MR60-28]}.fna
map_reads EQ60_MAG03 "${READS_60WR1:-}" $IN/${KEY[EQ60_MAG03]}.fna

# 6. RAK-PR hifiasm containment
[ -s "${RAKPR_MR60_2:-}" ] && minimap2 -x asm5 -c $RAKPR_MR60_2 MR60-2.fa > MR60-2_vs_rakpr.paf 2>/dev/null
[ -s "${RAKPR_MR60_28:-}" ] && minimap2 -x asm5 -c $RAKPR_MR60_28 MR60-28.fa > MR60-28_vs_rakpr.paf 2>/dev/null
echo REPLICON_DONE
