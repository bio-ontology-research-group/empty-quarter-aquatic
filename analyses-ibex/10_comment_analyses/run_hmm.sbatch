#!/bin/bash
#SBATCH --partition=batch
#SBATCH --job-name=aq_ko
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=logs/hmm_%j.log
: "${EQ_WORK_DIR:?set EQ_WORK_DIR; see analyses-ibex/env.example.sh}"

set -euo pipefail
module load hmmer/3.3.2
W=${EQ_WORK_DIR}/10_comment_analyses
CW=${EQ_WORK_DIR}/00_crosswalk/crosswalk.tsv
cd $W
mkdir -p domtbl
hmmpress -f target.hmm

# header for combined results
echo -e "catalog_key\ttarget\tquery\tfull_score\tbest_dom_score" > all_hits.tsv

# iterate proteomes from crosswalk (skip header)
tail -n +2 $CW | while IFS=$'\t' read -r ck genome source site mh es taxon class faa rest; do
  if [ ! -f "$faa" ]; then echo "MISSING_FAA $ck $faa" >> missing_faa.txt; continue; fi
  ot=domtbl/${ck}.domtbl
  hmmsearch --cpu 8 -T 0 --domtblout $ot target.hmm "$faa" > /dev/null 2>&1
  # parse domtblout: col1 target_protein, col4 query(KO/NAME), col8 full_seq_score, col14 best dom score (this domain)
  # Use full-seq score (col 8) and per-domain score (col 14). Keep best per (genome,KO).
  awk -v ck="$ck" 'NF && $1!~/^#/ {
      ko=$4; fs=$8+0; ds=$14+0;
      if(!(ko in bfs) || fs>bfs[ko]){bfs[ko]=fs}
      if(!(ko in bds) || ds>bds[ko]){bds[ko]=ds}
    }
    END{ for(k in bfs){ printf "%s\t%s\t%s\t%.2f\t%.2f\n", ck, k, k, bfs[k], bds[k] } }' $ot >> all_hits.tsv
done

echo "HMMSEARCH_DONE"
wc -l all_hits.tsv
