#!/bin/bash
# Stage the 211 package assemblies and protein sets as plain FASTA files named by catalogue key:
#   $B_WORK/inputs/genomes/<catalog_key>.fna   $B_WORK/inputs/proteins/<catalog_key>.faa
# and verify each against the SHA-256 recorded in data/genome_files.tsv.
#
# Mode 1 (default): decompress from $PKG_ROOT/data/{genomes,proteins}/*.gz.
# Mode 2 (package data/ not present on the cluster): ALT_MAP is a TSV "catalog_key<TAB>assembly_file|protein_file
#   <TAB>path" pointing at uncompressed copies (e.g. the original files on the cluster). Those copies are
#   accepted only if the SHA-256 of their content equals the SHA-256 of the decompressed package file,
#   which is read from $CONTENT_SHA (a "sha256  basename.gz" list produced by
#   `for f in data/genomes/*.fa.gz data/proteins/*.faa.gz; do echo "$(gzip -dc $f|sha256sum|cut -c1-64)  $(basename $f)"; done`).
set -euo pipefail
: "${PKG_ROOT:?set PKG_ROOT, see reproduction/env.example.sh}"; : "${B_WORK:?set B_WORK, see reproduction/env.example.sh}"
G=$B_WORK/inputs/genomes; P=$B_WORK/inputs/proteins; mkdir -p $G $P
fail=0; n=0
while IFS=$'\t' read -r key gid gtype site micro envs asm asm_sha prot prot_sha rest; do
  [ "$key" = catalog_key ] && continue
  for kind in genome protein; do
    if [ $kind = genome ]; then src=$asm; sha=$asm_sha; dst=$G/$key.fna; col=assembly_file
    else src=$prot; sha=$prot_sha; dst=$P/$key.faa; col=protein_file; fi
    alt=""; [ -n "${ALT_MAP:-}" ] && alt=$(awk -F'\t' -v k="$key" -v c=$col '$1==k && $2==c{print $3}' "$ALT_MAP")
    [ -s $dst ] && continue
    if [ -f "$PKG_ROOT/$src" ]; then
      got=$(sha256sum < "$PKG_ROOT/$src" | cut -c1-64)
      [ "$got" = "$sha" ] || { echo "SHA MISMATCH $src"; fail=1; continue; }
      gzip -dc "$PKG_ROOT/$src" > $dst
    elif [ -n "${CONTENT_SHA:-}" ] && [ -n "$alt" ] && [ -f "$alt" ]; then
      want=$(awk -v b="$(basename $src)" '$2==b{print $1}' "$CONTENT_SHA")
      got=$(sha256sum < "$alt" | cut -c1-64)
      [ -n "$want" ] && [ "$got" = "$want" ] || { echo "CONTENT MISMATCH $alt vs $src"; fail=1; continue; }
      cp "$alt" $dst
    else
      echo "MISSING $src"; fail=1
    fi
  done
  n=$((n+1))
done < $PKG_ROOT/data/genome_files.tsv
echo "staged $n genomes; genomes=$(ls $G | wc -l) proteins=$(ls $P | wc -l)"
exit $fail
