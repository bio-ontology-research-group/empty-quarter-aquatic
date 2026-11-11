#!/bin/bash
#SBATCH --job-name=reproA_genes
#SBATCH --partition=batch
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --array=1-211%60
# Per genome (array index = line of $REPRO_A_WORK/keys.txt):
#   1. Prodigal 2.6.3 gene prediction (isolates: single mode, table 11; MAGs: meta mode);
#   2. hmmsearch (HMMER 3.3.2, -T 0) of the proteins against the two original targeted KOfam
#      subsets (target.hmm of 10_comment_analyses, new_target.hmm of 12_phylo_trait), parsed exactly
#      as in the original scripts (best full-sequence and best domain score per KO);
#   3. hmmsearch --cut_ga against Pfam PF02788/PF00016/PF00101 (RuBisCO large chain N/C, small chain);
#   4. barrnap 0.9 rRNA prediction (16S presence).
set -euo pipefail
: "${REPRO_A_WORK:?set REPRO_A_WORK, see reproduction/env.example.sh}"
K=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$REPRO_A_WORK/keys.txt")
G=$REPRO_A_WORK/genomes/$K.fa
O=$REPRO_A_WORK/genes; mkdir -p "$O"/{faa,ffn,gff,target,pfam,rrna}
[ -n "${MOD_PRODIGAL:-}" ] && module load "$MOD_PRODIGAL"
[ -n "${MOD_HMMER:-}" ] && module load "$MOD_HMMER"
CPU=${SLURM_CPUS_PER_TASK:-4}

# Mode as in the analysed protein sets: single (normal) mode for isolates, metagenome mode for MAGs
# (established by re-predicting both ways and comparing with data/proteins; see REPORT.md).
GF=${GENOME_FILES_TSV:-$GENOME_DIR/../genome_files.tsv}
TYPE=$(awk -F'\t' -v k="$K" 'NR==1{for(i=1;i<=NF;i++) if($i=="genome_type") c=i; next} $1==k{print $c}' "$GF")
MODE=single; [ "$TYPE" = "MAG" ] && MODE=meta
echo "$K $TYPE prodigal -p $MODE"
if [ "$MODE" = meta ]; then
  prodigal -i "$G" -a "$O/faa/$K.faa" -d "$O/ffn/$K.ffn" -f gff -o "$O/gff/$K.gff" -p meta -q
else
  prodigal -i "$G" -a "$O/faa/$K.faa" -d "$O/ffn/$K.ffn" -f gff -o "$O/gff/$K.gff" -p single -g 11 -q
fi

parse() {  # domtblout -> catalog_key target query full_score best_dom_score (original awk)
  awk -v ck="$K" 'NF && $1!~/^#/ { ko=$4; fs=$8+0; ds=$14+0;
      if(!(ko in bfs) || fs>bfs[ko]){bfs[ko]=fs}
      if(!(ko in bds) || ds>bds[ko]){bds[ko]=ds} }
    END{ for(k in bfs){ printf "%s\t%s\t%s\t%.2f\t%.2f\n", ck, k, k, bfs[k], bds[k] } }' "$1"
}
for db in target new_target; do
  H=$REPRO_A_WORK/db/$db.hmm
  hmmsearch --cpu "$CPU" -T 0 --domtblout "$O/target/$K.$db.domtbl" "$H" "$O/faa/$K.faa" > /dev/null
  parse "$O/target/$K.$db.domtbl" > "$O/target/$K.$db.best.tsv"
done
hmmsearch --cpu "$CPU" --cut_ga --domtblout "$O/pfam/$K.rubisco.domtbl" "$PFAM_RUBISCO_HMM" "$O/faa/$K.faa" > /dev/null

if [ -n "${MOD_BARRNAP:-}" ]; then module load "$MOD_BARRNAP"; fi
barrnap --kingdom bac --threads "$CPU" --quiet "$G" > "$O/rrna/$K.gff" 2> /dev/null || barrnap --kingdom bac --threads "$CPU" "$G" > "$O/rrna/$K.gff"
echo "done $K $(grep -c '>' "$O/faa/$K.faa") proteins"
