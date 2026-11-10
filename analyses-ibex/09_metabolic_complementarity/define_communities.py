#!/usr/bin/env python3
"""Define SMETANA communities from the crosswalk and emit:
  - community member lists (one model path per line) for global-mode runs
  - focal subcommunity lists for detailed-mode runs
  - a union SMETANA medium (cpd IDs, no compartment suffix) from per-model media
"""
import csv, os, sys
from collections import defaultdict

CROSSWALK = sys.argv[1] if len(sys.argv) > 1 else "crosswalk.tsv"
OUTDIR = sys.argv[2] if len(sys.argv) > 2 else "communities"
os.makedirs(OUTDIR, exist_ok=True)

rows = []
with open(CROSSWALK) as f:
    r = csv.DictReader(f, delimiter="\t")
    for row in r:
        rows.append(row)

print(f"loaded {len(rows)} genomes")

def model_for(row):
    return row["model_path"]

# ---- global-mode communities: site x microhabitat ----
groups = defaultdict(list)
for row in rows:
    key = f"{row['site']}__{row['microhabitat']}"
    groups[key].append(row)

manifest = []
for key, members in sorted(groups.items()):
    path = os.path.join(OUTDIR, f"global__{key}.tsv")
    with open(path, "w") as f:
        for m in members:
            f.write(model_for(m) + "\n")
    manifest.append(("global", key, len(members), path))
    print(f"global {key}: {len(members)} models")

# ---- detailed-mode focal subcommunities ----
# (a) Site-60 division-of-labour set: surfacewater+biofilm carrying Sox/RuBisCO/nif/hyd
#     across the key genera. Cap at <=10 models, prefer trait carriers + co-occurring partners.
focal = {}

# Allorhizobium (rubisco/hyd) + Hydrogenophaga (nif/hyd) + partners in S60 biofilm/surfacewater
def pick(predicate, limit=None):
    sel = [r for r in rows if predicate(r)]
    if limit:
        sel = sel[:limit]
    return sel

# S60 biofilm focal: trait carriers + a few partners
s60_bf = [r for r in rows if r["site"] == "S60" and r["microhabitat"] == "biofilm"]
s60_wr = [r for r in rows if r["site"] == "S60" and r["microhabitat"] == "surfacewater"]

def is_carrier(r):
    return any(r[c] == "1" for c in ("rubisco_inmodel", "nif_inmodel", "sox_inmodel", "hyd_inmodel"))

# focal_s60_biofilm_DoL: prioritise the headline autotrophy/N2-fixation/H2 traits
# (rubisco, nif, hyd) over the abundant sox-only Bacillus, so the cross-feeding
# table captures the actual division-of-labour story. Cap at 10.
def rank(r):
    score = 0
    if r["nif_inmodel"] == "1": score += 4
    if r["rubisco_inmodel"] == "1": score += 3
    if r["hyd_inmodel"] == "1": score += 2
    if r["sox_inmodel"] == "1": score += 1
    return score
bf_carriers = sorted([r for r in s60_bf if is_carrier(r)], key=rank, reverse=True)
focal["focal_s60_biofilm_DoL"] = bf_carriers[:10]

# focal_s60_surfacewater_DoL: all S60 surfacewater (only 9 genomes)
focal["focal_s60_surfacewater_DoL"] = s60_wr

# focal_s60_Allorhizobium_partners: Allorhizobium genomes + Hydrogenophaga + Rubrivivax + Roseovarius + Pannonibacter (S60)
target_genera = ("Allorhizobium", "Hydrogenophaga", "Rubrivivax", "Roseovarius", "Pannonibacter")
s60 = [r for r in rows if r["site"] == "S60"]
genus_set = []
seen = set()
for g in target_genera:
    for r in s60:
        if r["gtdb_taxon"].startswith(g) and r["catalog_key"] not in seen:
            genus_set.append(r); seen.add(r["catalog_key"])
focal["focal_s60_DoL_genera"] = genus_set[:10]

for name, members in focal.items():
    path = os.path.join(OUTDIR, f"{name}.tsv")
    with open(path, "w") as f:
        for m in members:
            f.write(model_for(m) + "\n")
    manifest.append(("detailed", name, len(members), path))
    print(f"detailed {name}: {len(members)} models -> " +
          ", ".join(f"{m['gtdb_taxon']}({m['catalog_key']})" for m in members))

with open(os.path.join(OUTDIR, "MANIFEST.tsv"), "w") as f:
    f.write("mode\tcommunity\tn_models\tlistfile\n")
    for mode, key, n, path in manifest:
        f.write(f"{mode}\t{key}\t{n}\t{path}\n")

print("\nwrote MANIFEST.tsv with", len(manifest), "communities")
