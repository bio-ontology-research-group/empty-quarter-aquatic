#!/usr/bin/env python3
"""Lineage sharing between Site 59 and Site 60 from the package taxonomy and dRep clusters.

Counts named GTDB genera (genomes with an empty g__ are excluded, as in scripts/audit_manuscript.py),
genera restricted to one site, genera shared between sites, Site 59 genera with >= 5 genomes, and
species-level genome clusters (SGCs) containing genomes from both sites.

Usage: 41_lineage_sharing.py [--pkg PKG_ROOT] [--taxonomy TSV] --out DIR
  --taxonomy: optional two-column TSV (catalog_key or genome id, GTDB classification string) that
              replaces provenance/evidence/genome-metadata.tsv (used for agent A's re-run taxonomy).
"""
import re, argparse, collections, csv, json
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("--pkg", type=Path, default=Path(__file__).resolve().parents[3])
ap.add_argument("--taxonomy", type=Path)
ap.add_argument("--out", type=Path, required=True)
a = ap.parse_args()
gf = list(csv.DictReader(open(a.pkg / "data/genome_files.tsv"), delimiter="\t"))
site_of = {}
for r in gf:
    site_of[r["catalog_key"]] = r["site"]; site_of[r["genome_id"]] = r["site"]
tax = {}
if a.taxonomy:
    for row in csv.reader(open(a.taxonomy), delimiter="\t"):
        if row and row[0] in site_of:
            tax[row[0]] = row[1]
else:
    for r in csv.DictReader(open(a.pkg / "provenance/evidence/genome-metadata.tsv"), delimiter="\t"):
        tax[r["GenomeID"]] = r["GTDB classification"]

def rank(s, p):
    return next((x[3:] for x in s.split(";") if x.startswith(p)), "")

genera = collections.defaultdict(collections.Counter)
for g, s in tax.items():
    genera[rank(s, "g__")][site_of[g]] += 1
named = {g: c for g, c in genera.items() if g}
shared = {g: dict(c) for g, c in named.items() if len(c) == 2}
s59_ge5 = sorted(((g, c["S59"]) for g, c in named.items() if c["S59"] >= 5), key=lambda x: -x[1])

clusters = collections.defaultdict(set)
for r in csv.DictReader(open(a.pkg / "provenance/evidence/drep-clusters.csv")):
    clusters[r["secondary_cluster"]].add(site_of[re.sub(r"\.fa$", "", r["genome"])])
res = {
    "genomes": len(tax),
    "genomes_without_genus": sum(genera[""].values()),
    "named_genera": len(named),
    "named_genera_one_site": sum(len(c) == 1 for c in named.values()),
    "named_genera_one_site_pct": round(100 * sum(len(c) == 1 for c in named.values()) / len(named), 1),
    "named_genera_shared": shared,
    "site59_genera_ge5_genomes": s59_ge5,
    "site59_genera_ge5_count": len(s59_ge5),
    "sgc_total": len(clusters),
    "sgc_both_sites": sum(len(s) == 2 for s in clusters.values()),
}
a.out.mkdir(parents=True, exist_ok=True)
(a.out / "lineage_sharing.json").write_text(json.dumps(res, indent=2) + "\n")
print(json.dumps(res, indent=2))
