#!/bin/bash
#SBATCH --partition=batch
#SBATCH --job-name=B10_phylo
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --output=logs/B10_phylo_%j.out
# Rebuild the bac120 genome tree from the 211 package assemblies.
#  1. GTDB-Tk 2.5.2 identify + align (GTDB R226), as in analyses-ibex/12_phylo_trait/scripts/run_gtdbtk.sbatch.
#  2. FastTree 2.1.11 on the user MSA under
#       a) -lg -gamma : the settings recorded in the original FastTree log (LG + CAT20, Gamma20 rescaling)
#       b) -wag       : the model stated in Methods (WAG + CAT)
#       c) -lg -gamma on the shipped MSA (analyses-ibex/12_phylo_trait/aquatic_bac120.msa.fasta on IBEX),
#          to separate alignment differences from tree-search differences.
# Usage: source reproduction/env.sh; sbatch --chdir=$B_WORK 10_phylogeny.sbatch [SHIPPED_MSA]
set -euo pipefail
: "${PKG_ROOT:?set PKG_ROOT, see reproduction/env.example.sh}"; : "${B_WORK:?set B_WORK, see reproduction/env.example.sh}"
SHIPPED_MSA=${1:-}
W=$B_WORK/10_phylogeny; export TMPDIR=${SHORT_TMPDIR:-$B_WORK/tmp}/B10; mkdir -p $W $TMPDIR  # short path: GTDB-Tk puts multiprocessing sockets in --tmpdir; AF_UNIX paths must be < 108 chars
module load gtdb-tk/2.5.2
module load fasttree/2.1.11
gtdbtk --version | head -3 > $W/versions.txt
# FastTree prints its version on stderr in the log header; keep the first line of each log.

# Genomes staged by 00_stage_inputs.sh, named by catalogue key.
: > $W/batchfile.tsv
for f in $B_WORK/inputs/genomes/*.fna; do printf '%s\t%s\n' "$f" "$(basename $f .fna)" >> $W/batchfile.tsv; done
echo "genomes: $(wc -l < $W/batchfile.tsv)"

if [ ! -s $W/gtdbtk/align/gtdbtk.bac120.user_msa.fasta.gz ]; then
  gtdbtk identify --extension fna --batchfile $W/batchfile.tsv --out_dir $W/gtdbtk --cpus $SLURM_CPUS_PER_TASK --tmpdir $TMPDIR
  gtdbtk align --identify_dir $W/gtdbtk --out_dir $W/gtdbtk --cpus $SLURM_CPUS_PER_TASK --tmpdir $TMPDIR
fi
zcat $W/gtdbtk/align/gtdbtk.bac120.user_msa.fasta.gz > $W/rebuilt_bac120.msa.fasta
echo "MSA sequences: $(grep -c '>' $W/rebuilt_bac120.msa.fasta)"

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
FastTreeMP -lg -gamma $W/rebuilt_bac120.msa.fasta > $W/rebuilt_lg_gamma.tree 2> $W/rebuilt_lg_gamma.log
FastTreeMP -wag $W/rebuilt_bac120.msa.fasta > $W/rebuilt_wag_cat.tree 2> $W/rebuilt_wag_cat.log
if [ -n "$SHIPPED_MSA" ] && [ -s "$SHIPPED_MSA" ]; then
  FastTreeMP -lg -gamma "$SHIPPED_MSA" > $W/shippedmsa_lg_gamma.tree 2> $W/shippedmsa_lg_gamma.log
fi
head -1 $W/rebuilt_lg_gamma.log >> $W/versions.txt
md5sum $W/rebuilt_bac120.msa.fasta $W/*.tree > $W/md5.txt
echo PHYLO_DONE
