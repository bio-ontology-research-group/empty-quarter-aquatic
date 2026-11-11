#!/bin/bash
#SBATCH --partition=batch
#SBATCH --job-name=B30_pan
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --output=logs/B30_pan_%j.out
# Within-genus pangenomes of the five Site 59 halophile genera.
#   1. Prokka 1.14.6 (--kingdom Bacteria --addgenes) on the staged package assemblies of every genome whose
#      GTDB genus (analyses-ibex/crosswalk.tsv, column gtdb_taxon) is Salinivibrio, Halomonas,
#      Vreelandella, Idiomarina or Marinobacter.
#   2. Panaroo 1.5.2 --clean-mode strict (the tool and mode stated in Methods), per genus.
#   3. Roary 3.13.0 -e --mafft -i 95 -cd 95 (the tool and settings of the original
#      analyses-ibex/05_strain_pangenome/03_roary.sbatch) on the same new GFFs and, if ORIG_GFF_ROOT is
#      given (<root>/<genus>/gff/*.gff from the original run), on the original GFFs.
# Usage: source reproduction/env.sh; sbatch --chdir=$B_WORK 30_pangenome.sbatch [ORIG_GFF_ROOT]
set -euo pipefail
: "${PKG_ROOT:?set PKG_ROOT, see reproduction/env.example.sh}"; : "${B_WORK:?set B_WORK, see reproduction/env.example.sh}"; : "${CONDA_ROOT:?set CONDA_ROOT, see reproduction/env.example.sh}"
ORIG=${1:-}
W=$B_WORK/30_pangenome; mkdir -p $W/prokka $B_WORK/tmp; export TMPDIR=${SHORT_TMPDIR:-$B_WORK/tmp}; mkdir -p "$TMPDIR"  # short path: Python multiprocessing sockets fail on long TMPDIR paths
GENERA="Salinivibrio Halomonas Vreelandella Idiomarina Marinobacter"
awk -F'\t' 'NR>1{split($7,a," "); g=a[1]; if (g ~ /^(Salinivibrio|Halomonas|Vreelandella|Idiomarina|Marinobacter)$/) print $1"\t"$2"\t"$3"\t"$4"\t"g}' \
  $PKG_ROOT/analyses-ibex/crosswalk.tsv > $W/target_genomes.tsv
echo "target genomes: $(wc -l < $W/target_genomes.tsv)"

# Panaroo environment (bioconda panaroo=1.5.2), created once under $B_WORK/envs.
source $CONDA_ROOT/etc/profile.d/conda.sh
PENV=$B_WORK/envs/panaroo-py312   # Panaroo 1.5.2 + Biopython 1.84 needs Python <= 3.12
export CONDA_PKGS_DIRS=$B_WORK/conda_pkgs   # private package cache (the shared cache had a corrupted scipy)
if [ ! -x $PENV/bin/panaroo ]; then
  conda create -y -p $PENV -c conda-forge -c bioconda panaroo=1.5.2 biopython=1.84 "numpy<2" python=3.12 > $W/panaroo_env.log 2>&1
fi
# Panaroo 1.5.2 cannot read Prokka GFF3 with Biopython >= 1.85 ("FASTA file contains comments"); pin 1.84.
# ... and numpy < 2 (Biopython 1.84 calls ndarray.tostring, removed in numpy 2).
$PENV/bin/python -c "import Bio,numpy,sys; sys.exit(0 if Bio.__version__ == '1.84' and numpy.__version__ < '2' else 1)" || \
  conda install -y -p $PENV -c conda-forge -c bioconda biopython=1.84 "numpy<2" >> $W/panaroo_env.log 2>&1

module load prokka/1.14.6
prokka --version > $W/versions.txt 2>&1
run_prokka() {  # key genome
  local key=$1 gid=$2 tag
  tag=$(echo "$gid" | tr -c 'A-Za-z0-9\n' '_' | cut -c1-20)
  [ -s $W/prokka/$gid/$gid.gff ] && return 0
  prokka --cpus 4 --kingdom Bacteria --addgenes --force --outdir $W/prokka/$gid --prefix $gid \
         --locustag $tag $B_WORK/inputs/genomes/$key.fna > $W/prokka/$gid.log 2>&1
}
export -f run_prokka; export W B_WORK
cut -f1,2 $W/target_genomes.tsv | xargs -P 8 -n 2 bash -c 'run_prokka "$0" "$1"'
module unload prokka/1.14.6

for g in $GENERA; do
  mkdir -p $W/$g/gff
  awk -F'\t' -v g=$g '$5==g{print $2}' $W/target_genomes.tsv | while read -r gid; do cp -f $W/prokka/$gid/$gid.gff $W/$g/gff/$gid.gff; done
  echo "$g: $(ls $W/$g/gff | wc -l) GFFs"
  if [ ! -s $W/$g/panaroo/gene_presence_absence.csv ]; then
    rm -rf $W/$g/panaroo
    PATH=$PENV/bin:$PATH panaroo -i $W/$g/gff/*.gff -o $W/$g/panaroo --clean-mode strict -t $SLURM_CPUS_PER_TASK \
      > $W/$g/panaroo.log 2>&1
  fi
done
$PENV/bin/panaroo --version >> $W/versions.txt 2>&1 || true

module load roary/3.13.0 mafft/7.505-with-extensions
roary --version >> $W/versions.txt 2>&1 || true
for g in $GENERA; do
  [ -s $W/$g/roary_new/gene_presence_absence.csv ] || { rm -rf $W/$g/roary_new; roary -e --mafft -p $SLURM_CPUS_PER_TASK -i 95 -cd 95 -f $W/$g/roary_new $W/$g/gff/*.gff > $W/$g/roary_new.log 2>&1; }
  if [ -n "$ORIG" ] && [ -d $ORIG/$g/gff ]; then
    [ -s $W/$g/roary_origgff/gene_presence_absence.csv ] || { rm -rf $W/$g/roary_origgff; roary -e --mafft -p $SLURM_CPUS_PER_TASK -i 95 -cd 95 -f $W/$g/roary_origgff $ORIG/$g/gff/*.gff > $W/$g/roary_origgff.log 2>&1; }
  fi
done
echo PAN_DONE
