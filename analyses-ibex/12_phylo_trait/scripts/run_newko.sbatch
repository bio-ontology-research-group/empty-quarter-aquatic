#!/bin/bash
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --job-name=aq_newko
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/12_phylo_trait/scripts/newko_%j.log
set -euo pipefail
module load hmmer/3.3.2
W=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/12_phylo_trait
MAN=/ibex/scratch/projects/c2014/rob/metagenomics/06_aquatic_scavenging/metadata/manifest.tsv
cd $W/hmm
echo -e "catalog_key\ttarget\tquery\tfull_score\tbest_dom_score" > $W/new_hits.tsv
while IFS=$'\t' read -r ck genome source site faa taxon; do
  [ -f "$faa" ] || { echo "MISSING_FAA $ck $faa" >> $W/missing_faa.txt; continue; }
  ot=domtbl/${ck}.domtbl
  hmmsearch --cpu 8 -T 0 --domtblout $ot new_target.hmm "$faa" > /dev/null 2>&1
  awk -v ck="$ck" 'NF && $1!~/^#/ {
      ko=$4; fs=$8+0; ds=$14+0;
      if(!(ko in bfs) || fs>bfs[ko]){bfs[ko]=fs}
      if(!(ko in bds) || ds>bds[ko]){bds[ko]=ds}
    }
    END{ for(k in bfs){ printf "%s\t%s\t%s\t%.2f\t%.2f\n", ck, k, k, bfs[k], bds[k] } }' $ot >> $W/new_hits.tsv
done < $MAN
echo "NEWKO_DONE"; wc -l $W/new_hits.tsv
