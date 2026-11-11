#!/usr/bin/env python3
"""Per-genus gene presence (KOfam) for Site 59 genomes, used by Fig. 6c.

For each genus, the fraction of Site 59 member genomes with >= 1 gene assigned
to the KO of each gene. Paths are relative to the repository root.
"""
import argparse
import csv
import gzip
import os
import re
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GENERA = ["Salinivibrio", "Halomonas", "Vreelandella", "Idiomarina", "Marinobacter"]
GENES = [("recA", "K03553"), ("lexA", "K01356"), ("dinB", "K02346"), ("umuC", "K03502"),
         ("umuD", "K03503"), ("imuA", "K14160"), ("imuB", "K14161"), ("dnaE2", "K14162"),
         ("ectA", "K06718"), ("ectB", "K00836"), ("ectC", "K06720")]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--ko-counts", default="reproduction/A_genomes/results/ko_counts.tsv.gz")
    ap.add_argument("--metadata", default="provenance/evidence/genome-metadata.tsv")
    ap.add_argument("--out", default="analyses-ibex/05_strain_pangenome/genus_gene_presence_kofam.tsv")
    a = ap.parse_args()
    rp = lambda p: p if os.path.isabs(p) else os.path.join(ROOT, p)

    members = defaultdict(set)
    with open(rp(a.metadata), newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            m = re.search(r"g__([^;]+)", r["GTDB classification"])
            if m and m.group(1) in GENERA and "59" in r["sample origin"]:
                members[m.group(1)].add(r["sequencing ID"])

    kos = {ko for _, ko in GENES}
    carriers = defaultdict(set)
    with gzip.open(rp(a.ko_counts), "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["KO"] in kos and int(r["n_genes"]) > 0:
                carriers[r["KO"]].add(r["catalog_key"])

    with open(rp(a.out), "w") as o:
        o.write("genus\tgene\tKO\tn_present\tn_total\tfraction\tgenomes_present\n")
        for g in GENERA:
            for gene, ko in GENES:
                pres = sorted(members[g] & carriers[ko])
                n = len(members[g])
                o.write(f"{g}\t{gene}\t{ko}\t{len(pres)}\t{n}\t{len(pres)/n:.4f}\t{';'.join(pres)}\n")


if __name__ == "__main__":
    main()
