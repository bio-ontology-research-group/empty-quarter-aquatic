#!/bin/bash
# Compare the current gapseq sequence DB with the one shipped in the gapseq-1.4.0 conda package:
# files only in one of them, files present in both with different content, and mtime months.
# usage: 13_seqdb_diff.sh CURRENT_SEQ_DIR PACKAGE_SEQ_DIR OUT_TSV
set -euo pipefail
A=$1; B=$2; O=$3
(cd "$A" && find . -type f | LC_ALL=C sort) > "$O.cur"; (cd "$B" && find . -type f | LC_ALL=C sort) > "$O.pkg"
{
echo -e "measure\tvalue"
echo -e "files_current\t$(wc -l < "$O.cur")"
echo -e "files_package\t$(wc -l < "$O.pkg")"
echo -e "only_current\t$(comm -23 "$O.cur" "$O.pkg" | wc -l)"
echo -e "only_package\t$(comm -13 "$O.cur" "$O.pkg" | wc -l)"
n=0; d=0; while read -r f; do if cmp -s "$A/$f" "$B/$f"; then n=$((n+1)); else d=$((d+1)); fi; done < <(comm -12 "$O.cur" "$O.pkg")
echo -e "both_identical\t$n"
echo -e "both_different\t$d"
} > "$O"
rm -f "$O.cur" "$O.pkg"; cat "$O"
