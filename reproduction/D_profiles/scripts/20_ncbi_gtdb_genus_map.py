#!/usr/bin/env python3
"""NCBI genus -> GTDB R226 genus and phylum (majority assignment over the GTDB genomes carrying the NCBI genus).
usage: 20_ncbi_gtdb_genus_map.py bac120_metadata_r226.tsv.gz ar53_metadata_r226.tsv.gz > ncbi_to_gtdb_genus.tsv"""
import csv, gzip, sys, collections
csv.field_size_limit(10**9)
cnt = collections.defaultdict(collections.Counter)
def rank(tax, p):
    for x in tax.split(";"):
        if x.startswith(p): return x[3:]
    return ""
for f in sys.argv[1:]:
    with gzip.open(f, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            ng = rank(r["ncbi_taxonomy"], "g__"); gg = rank(r["gtdb_taxonomy"], "g__")
            if ng and gg: cnt[ng][(gg, rank(r["gtdb_taxonomy"], "p__"), rank(r["gtdb_taxonomy"], "d__"))] += 1
print("ncbi_genus\tgtdb_genus\tgtdb_phylum\tgtdb_domain\tn_genomes_majority\tn_genomes_total")
for ng in sorted(cnt):
    (gg, ph, dom), n = cnt[ng].most_common(1)[0]
    print(ng, gg, ph, dom, n, sum(cnt[ng].values()), sep="\t")
