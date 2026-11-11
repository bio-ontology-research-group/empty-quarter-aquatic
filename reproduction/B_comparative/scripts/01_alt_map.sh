#!/bin/bash
# Optional (used on IBEX, where data/ was not uploaded): build ALT_MAP / CONTENT_SHA for 00_stage_inputs.sh by
# matching the SHA-256 of the decompressed package files (CONTENT_SHA, computed where the package is) against
# uncompressed copies in the directories given as arguments.
# Usage: CONTENT_SHA=pkg_content_sha.txt 01_alt_map.sh DIR [DIR ...] > alt_map.tsv
set -euo pipefail
: "${PKG_ROOT:?set PKG_ROOT, see reproduction/env.example.sh}"; : "${CONTENT_SHA:?set CONTENT_SHA, see reproduction/env.example.sh}"
declare -A path_of
for d in "$@"; do for f in "$d"/*; do [ -f "$f" ] && path_of[$(sha256sum < "$f" | cut -c1-64)]="$f"; done; done
tail -n +2 $PKG_ROOT/data/genome_files.tsv | while IFS=$'\t' read -r key gid gtype site micro envs asm asm_sha prot rest; do
  for pair in "assembly_file:$asm" "protein_file:$prot"; do
    col=${pair%%:*}; b=$(basename ${pair#*:})
    h=$(awk -v b="$b" '$2==b{print $1}' "$CONTENT_SHA")
    [ -n "${path_of[$h]:-}" ] && printf '%s\t%s\t%s\n' "$key" "$col" "${path_of[$h]}"
  done
done
