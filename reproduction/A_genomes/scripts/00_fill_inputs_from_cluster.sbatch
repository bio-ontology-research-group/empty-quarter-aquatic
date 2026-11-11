#!/bin/bash
#SBATCH --job-name=reproA_fill
#SBATCH --partition=batch
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
# Optional transfer shortcut, used because copying data/genomes to the cluster was slow:
# complete $GENOME_DIR with gzip copies of the original cluster files whose SHA-256 equals the
# checksum recorded for the analysed file (provenance/ibex-file-manifest.tsv). Files already in
# $GENOME_DIR (copied from the package) are left untouched. ORIG_ASSEMBLY_LIST is a TSV of
# catalog_key, original path, sha256 (built from the manifest by replacing its root variables).
# 01_stage.sbatch afterwards re-checks every decompressed file against data/genome_files.tsv.
set -euo pipefail
: "${ORIG_ASSEMBLY_LIST:?set ORIG_ASSEMBLY_LIST, see reproduction/env.example.sh}"
DEST=${FILL_DEST:-${GENOME_DIR:?set GENOME_DIR, see reproduction/env.example.sh}}; EXT=${FILL_EXT:-.fa.gz}   # proteins: FILL_DEST=<protein dir> FILL_EXT=.faa.gz
n=0; bad=0
while IFS=$'\t' read -r key path sha; do
  out=$DEST/$key$EXT
  if [ -s "$out" ] && gzip -t "$out" 2>/dev/null; then continue; fi
  got=$(sha256sum "$path" | cut -d' ' -f1)
  if [ "$got" != "$sha" ]; then echo "MISMATCH $key $path"; bad=$((bad+1)); continue; fi
  gzip -c "$path" > "$out.tmp" && mv "$out.tmp" "$out"; n=$((n+1))
done < "$ORIG_ASSEMBLY_LIST"
echo "filled $n assemblies from verified originals; mismatches $bad; total $(ls "$DEST"/*$EXT | wc -l)"
[ "$bad" -eq 0 ]
