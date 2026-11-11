#!/bin/bash
#SBATCH --partition=batch
#SBATCH --job-name=B40_endem
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=160G
#SBATCH --output=logs/B40_endem_%j.out
# Global reference similarity ("endemicity") of the 211 package assemblies against the
# 143,614 GTDB R226 species representatives.
#   a) skani 0.3.1 sketch of the GTDB R226 representatives (default parameters), as in
#      analyses-ibex/07_endemicity/scripts/sketch_gtdb.sh
#   b) skani search --qi -s 75 : the original mode (every contig is a separate query)
#   c) skani search -s 75      : genome-level query (one ANI / AF per genome)
#   d) fastANI (the tool named in Methods) of each genome against the 10 best skani
#      references from b) and c) combined.
# Usage: source reproduction/env.sh; sbatch --chdir=$B_WORK 40_endemicity.sbatch
set -euo pipefail
: "${PKG_ROOT:?set PKG_ROOT, see reproduction/env.example.sh}"; : "${B_WORK:?set B_WORK, see reproduction/env.example.sh}"
W=$B_WORK/40_endemicity; mkdir -p $W $B_WORK/tmp; export TMPDIR=$B_WORK/tmp
module load gtdb-tk/2.5.2                       # provides skani 0.3.1 and fastANI in its environment
: "${GTDBTK_DATA_PATH:?set GTDBTK_DATA_PATH, see reproduction/env.example.sh}"
SKDIR=$GTDBTK_DATA_PATH/skani
T=$SLURM_CPUS_PER_TASK
{ skani --version; fastANI --version 2>&1 | head -1; } > $W/versions.txt

mkdir -p $W/genomes
for f in $B_WORK/inputs/genomes/*.fna; do k=$(basename $f .fna); ln -sf $f $W/genomes/$k.fasta; echo $W/genomes/$k.fasta; done > $W/query_paths.txt
echo "queries: $(wc -l < $W/query_paths.txt)"

if [ ! -s $W/gtdb226_skani_db/sketches.db ]; then
  awk -v base="$SKDIR/" '{print base $2 $1}' $SKDIR/genome_paths.tsv > $W/gtdb226_ref_paths.txt
  echo "references: $(wc -l < $W/gtdb226_ref_paths.txt)"
  rm -rf $W/gtdb226_skani_db
  skani sketch -l $W/gtdb226_ref_paths.txt -o $W/gtdb226_skani_db -t $T
fi
skani search --qi -d $W/gtdb226_skani_db --ql $W/query_paths.txt -o $W/skani_qi.tsv -t $T -s 75
skani search      -d $W/gtdb226_skani_db --ql $W/query_paths.txt -o $W/skani_genome.tsv -t $T -s 75

# fastANI on the 10 best skani candidates per genome (union of both search modes).
python3 - "$W" <<'PY'
import csv, os, sys, collections
W = sys.argv[1]
cand = collections.defaultdict(dict)
for f in ("skani_qi.tsv", "skani_genome.tsv"):
    with open(os.path.join(W, f)) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            q = os.path.basename(r["Query_file"]).removesuffix(".fasta")
            a = float(r["ANI"])
            if a > cand[q].get(r["Ref_file"], 0):
                cand[q][r["Ref_file"]] = a
with open(os.path.join(W, "fastani_pairs.tsv"), "w") as out:
    for q, refs in cand.items():
        for ref, _ in sorted(refs.items(), key=lambda x: -x[1])[:10]:
            out.write(f"{W}/genomes/{q}.fasta\t{ref}\n")
PY
: > $W/fastani.tsv
cut -f1 $W/fastani_pairs.tsv | sort -u | while read -r q; do
  awk -F'\t' -v q="$q" '$1==q{print $2}' $W/fastani_pairs.tsv > $TMPDIR/refs_$$.txt
  fastANI -q "$q" --rl $TMPDIR/refs_$$.txt -t $T -o $TMPDIR/fa_$$.out >/dev/null 2>&1 || true
  cat $TMPDIR/fa_$$.out >> $W/fastani.tsv 2>/dev/null || true
done
wc -l $W/skani_qi.tsv $W/skani_genome.tsv $W/fastani.tsv
echo ENDEM_DONE
