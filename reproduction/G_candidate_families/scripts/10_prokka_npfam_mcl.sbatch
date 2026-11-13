#!/bin/bash
# Candidate protein families of Text S2: Prokka annotation of the 124 isolate assemblies, DIAMOND search of the
# hypothetical and putative proteins against the novel metagenome protein families (NMPFamsDB), and MCL
# clustering of the hit graph.
#SBATCH --job-name=aqG_npf
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --time=06:00:00
#SBATCH --output=logs/npf_%j.out
set -euo pipefail
: "${AQ_ROOT:?set AQ_ROOT, see reproduction/env.example.sh}"; : "${AQ_WORK:?set AQ_WORK, see reproduction/env.example.sh}"
module load singularity
IMG=$AQ_ROOT/sw/images; SX="singularity exec -B $AQ_ROOT,$AQ_WORK"
T=${SLURM_CPUS_ON_NODE:-192}; PAR=${PROKKA_PARALLEL:-12}
O=$AQ_WORK/G_candidate_families; mkdir -p "$O/fa" "$O/prokka" "$O/tmp"; cd "$O"
export SX IMG AQ_ROOT O T PAR
one(){ k=$1; [ -s "prokka/$k/$k.gff" ] && return 0
  gzip -dc "$AQ_ROOT/inputs/genomes/$k.fa.gz" > "fa/$k.fasta"
  $SX $IMG/prokka_1.14.6.sif prokka --outdir "prokka/$k" --prefix "$k" --cpus $((T/PAR)) --force "fa/$k.fasta" > "prokka/$k.log" 2>&1 || echo "FAIL $k"
  ( cd "prokka/$k" && ls | grep -v -E '\.(gff|faa|tsv|txt)$' | xargs -r rm -f ); rm -f "fa/$k.fasta"; }
export -f one
awk -F'\t' 'NR>1 && $3=="WGS" {print $1}' "$AQ_ROOT/inputs/genome_files.tsv" | xargs -P $PAR -I{} bash -c 'one {}'
echo "prokka annotations: $(ls prokka/*/*.gff | wc -l)"
# hypothetical and putative proteins, named <genome>|<locus tag>; gene table for the context step
python3 - <<'PY'
import glob, os, re, gzip
n = h = 0
with open("all_samples_hypo.faa", "w") as out, gzip.open("prokka_genes.tsv.gz", "wt") as gt:
    gt.write("genome\tcontig\tstart\tlocus_tag\tgene\tproduct\n")
    for d in sorted(glob.glob("prokka/*/")):
        k = os.path.basename(d.rstrip("/")); keep = False
        for line in open(f"{d}{k}.faa"):
            if line[0] == ">":
                n += 1; keep = "hypothetical" in line.lower() or "putative" in line.lower()
                if keep: h += 1; out.write(f">{k}|{line[1:].split()[0]}\n")
            elif keep: out.write(line)
        for line in open(f"{d}{k}.gff"):
            if line.startswith("##FASTA"): break
            c = line.rstrip("\n").split("\t")
            if len(c) < 9 or c[2] != "CDS": continue
            a = dict(x.split("=", 1) for x in c[8].split(";") if "=" in x)
            gt.write(f"{k}\t{c[0]}\t{c[3]}\t{a.get('ID','')}\t{a.get('gene','')}\t{a.get('product','')}\n")
print(f"proteins\t{n}\nhypothetical_or_putative\t{h}")
PY
# reference families: one FASTA from the NMPFamsDB archive (no extraction to single files)
[ -s all_npfam.dmnd ] || { tar -xzOf "$AQ_ROOT/db/nmpfams/sequences_all.tgz" > tmp/all_npfam.fasta
  echo -e "reference_sequences\t$(grep -c '>' tmp/all_npfam.fasta)"
  $SX $IMG/diamond_2.1.11.sif diamond makedb --in tmp/all_npfam.fasta -d all_npfam --threads $T > makedb.log 2>&1; rm -f tmp/all_npfam.fasta; }
$SX $IMG/diamond_2.1.11.sif diamond blastp -d all_npfam.dmnd -q all_samples_hypo.faa -o all2npfam.tsv --threads $T > diamond.log 2>&1
cut -f1,2,3 all2npfam.tsv > all2npfam.abc
$SX $IMG/mcl_22.282.sif mcl all2npfam.abc --abc -I 2.0 -o mcl_clusters_all2npfam2.0.txt > mcl.log 2>&1
echo -e "queries_with_hit\t$(cut -f1 all2npfam.tsv | sort -u | wc -l)\nhits\t$(wc -l < all2npfam.tsv)"
mkdir -p results; cp mcl_clusters_all2npfam2.0.txt prokka_genes.tsv.gz results/; gzip -c all2npfam.tsv > results/all2npfam.tsv.gz
