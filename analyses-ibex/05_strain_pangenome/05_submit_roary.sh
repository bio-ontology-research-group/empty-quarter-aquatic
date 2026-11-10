#!/bin/bash
# After MAG prokka is done: build per-genus GFF dirs and submit one roary job per genus.
set -euo pipefail
BASE=/ibex/scratch/projects/c2014/rob/metagenomics/07_aquatic_paper/05_strain_pangenome
R=$BASE/scripts

bash $R/02_build_genus_gffs.sh

for g in Salinivibrio Halomonas Vreelandella Idiomarina Marinobacter; do
  n=$(ls "$BASE/$g/gff/"*.gff 2>/dev/null | wc -l)
  if [ "$n" -lt 3 ]; then echo "SKIP $g (only $n GFFs)"; continue; fi
  jid=$(sbatch --parsable --job-name=roary_$g $R/03_roary.sbatch $g)
  echo "submitted roary_$g ($n genomes): job $jid"
done
