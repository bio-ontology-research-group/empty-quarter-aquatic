#!/bin/bash
#SBATCH --job-name=reproA_stage
#SBATCH --partition=batch
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
# Decompress the 211 package assemblies into $REPRO_A_WORK/genomes/<catalog_key>.fa,
# write the key list and the assembly statistics, and fetch/press the Pfam RuBisCO profiles.
# Submit from anywhere after `source reproduction/env.sh`:  sbatch -o $REPRO_A_WORK/logs/%x_%j.out 01_stage.sbatch
set -euo pipefail
: "${REPRO_A_WORK:?set REPRO_A_WORK, see reproduction/env.example.sh}"; : "${GENOME_DIR:?set GENOME_DIR, see reproduction/env.example.sh}"
SCRIPTS=${SCRIPTS:-$REPRO_A_WORK/scripts}
mkdir -p "$REPRO_A_WORK"/{genomes,db,logs,tables}
n=0
for f in "$GENOME_DIR"/*.fa.gz; do
  k=$(basename "$f" .fa.gz)
  gzip -dc "$f" > "$REPRO_A_WORK/genomes/$k.fa"
  n=$((n+1))
done
ls "$REPRO_A_WORK"/genomes/*.fa | xargs -n1 basename | sed 's/\.fa$//' | sort > "$REPRO_A_WORK/keys.txt"
echo "staged $n genomes; keys: $(wc -l < "$REPRO_A_WORK/keys.txt")"
# The decompressed assemblies must be the analysed files (SHA-256 of data/genome_files.tsv).
GF=${GENOME_FILES_TSV:-$GENOME_DIR/../genome_files.tsv}
if [ -s "$GF" ]; then
  bad=0
  while IFS=$'\t' read -r key sha; do
    got=$(sha256sum "$REPRO_A_WORK/genomes/$key.fa" | cut -d' ' -f1)
    [ "$got" = "$sha" ] || { echo "CHECKSUM MISMATCH $key"; bad=$((bad+1)); }
  done < <(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="assembly_sha256") c=i; next} {print $1"\t"$c}' "$GF")
  echo "checksum mismatches: $bad"; [ "$bad" -eq 0 ] || exit 1
fi
python3 "$SCRIPTS/genome_stats.py" "$REPRO_A_WORK/genomes" "$REPRO_A_WORK/tables/genome_stats.tsv"

# Pfam profiles for the RuBisCO large chain (N- and C-terminal domains) and small chain.
if [ ! -s "$PFAM_RUBISCO_HMM" ]; then
  [ -n "${MOD_HMMER:-}" ] && module load "$MOD_HMMER"
  : > "$PFAM_RUBISCO_HMM"
  for p in PF02788 PF00016 PF00101; do
    if [ -s "$REPRO_A_WORK/db/$p.hmm.gz" ]; then gzip -dc "$REPRO_A_WORK/db/$p.hmm.gz" >> "$PFAM_RUBISCO_HMM"
    else curl -sfL "https://www.ebi.ac.uk/interpro/api/entry/pfam/$p?annotation=hmm" | gzip -dc >> "$PFAM_RUBISCO_HMM"; fi
  done
  hmmpress -f "$PFAM_RUBISCO_HMM"
fi
grep -E '^(NAME|ACC)' "$PFAM_RUBISCO_HMM"

# Targeted KOfam subsets rebuilt from the KOfam profile directory (KOFAM_PROFILE_DIR/K*.hmm) for
# the KOs of the two original threshold tables; compared with the shipped original target.hmm.
[ -n "${MOD_HMMER:-}" ] && module load "$MOD_HMMER"
for db in target new_target; do
  case $db in target) T=$TARGET_THRESH;; new_target) T=$NEW_TARGET_THRESH;; esac
  : > "$REPRO_A_WORK/db/$db.hmm"
  for ko in $(awk -F'\t' 'NR>1{print $1}' "$T"); do cat "$KOFAM_PROFILE_DIR/$ko.hmm" >> "$REPRO_A_WORK/db/$db.hmm"; done
  hmmpress -f "$REPRO_A_WORK/db/$db.hmm" > /dev/null
  echo "$db: $(grep -c ^NAME "$REPRO_A_WORK/db/$db.hmm") profiles"
done
if [ -s "$TARGET_HMM" ]; then
  # profiles are concatenated in threshold-table order, the original in kos.list order: compare sorted lines
  if cmp -s <(sort "$TARGET_HMM") <(sort "$REPRO_A_WORK/db/target.hmm"); then
    echo "rebuilt target.hmm contains the same 41 profiles as the original target.hmm (order-independent comparison)"
  else
    echo "WARNING: rebuilt target.hmm differs from the original target.hmm"
    diff <(grep ^NAME "$TARGET_HMM") <(grep ^NAME "$REPRO_A_WORK/db/target.hmm") | head || true
  fi
fi
