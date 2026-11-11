#!/usr/bin/env python3
"""Build the genome -> catalog membership crosswalk for the 211 aquatic genomes.

Joins:
  manifest.tsv          : key, genome, source(WGS/MAG), site(S59/S60), protein_faa, gtdb_taxon
  culture_cond_tmp.tsv  : isolate GenomeID -> env_sample, sample_type(microhabitat), medium
  dem123.tsv            : key -> class + FBA-model functional flags (rubisco/nif/sox/hyd/...)
  run_keys.txt          : keys that have a gapsmith metabolic (SBML) model
MAG microhabitat is parsed from the bin name (e.g. METAMDBG-CONCOCT-59-WR1_11 -> 59-WR1).
"""
import csv, os, re

WD = os.path.dirname(os.path.abspath(__file__))
import os
for _v in ('EQ_METAGENOMICS_SCRATCH',):
    if _v not in os.environ:
        raise SystemExit(f"set environment variable {_v} (see analyses-ibex/env.example.sh)")
GAP = os.path.expandvars("${EQ_METAGENOMICS_SCRATCH}/06_aquatic_scavenging/gapsmith_models")

def load_tsv(name):
    with open(os.path.join(WD, name)) as f:
        return list(csv.reader(f, delimiter="\t"))

# microhabitat code -> label
HAB = {"WR": "surfacewater", "MD": "sediment", "SR": "saltcrust_soil", "BF": "biofilm"}

def hab_from_code(code):  # code like WR1, MD2, BF1, SR1
    m = re.match(r"([A-Z]{2})\d*", code)
    return HAB.get(m.group(1), "unknown") if m else "unknown"

# 1) culture conditions: isolate -> (env_sample, microhabitat, medium)
cond = {}
for r in load_tsv("culture_cond_tmp.tsv")[1:]:
    if len(r) >= 4 and r[0].strip():
        cond[r[0].strip()] = (r[1].strip(), r[2].strip(), r[3].strip())

# 2) dem123 functional flags keyed by catalog key (col0)
dem_rows = load_tsv("dem123.tsv")
dem_hdr = dem_rows[0]
dem = {r[0]: dict(zip(dem_hdr, r)) for r in dem_rows[1:] if r and r[0]}
FLAGS = ["cls", "maxbio", "rubisco_inmodel", "cbb_competent", "nif_inmodel",
         "nif_flux_capable", "hyd_inmodel", "hyd_coupled", "sox_inmodel", "ox_S_capable"]

# 3) keys with a metabolic model
model_keys = {l.strip() for l in open(os.path.join(WD, "run_keys.txt")) if l.strip()}

# 4) parse MAG microhabitat from bin name: capture <site>-<HAB><n>
mag_hab_re = re.compile(r"-(\d{2})-([A-Z]{2}\d+)")

out_cols = ["catalog_key", "genome", "source", "site", "microhabitat", "env_sample",
            "gtdb_taxon", "class", "protein_faa", "has_model", "model_path"] + FLAGS[2:]
rows = []
for r in load_tsv("manifest.tsv"):
    key, genome, source, site, faa, taxon = r[0], r[1], r[2], r[3], r[4], r[5]
    env_sample = microhab = ""
    if source == "WGS":
        if genome in cond:
            env_sample, st, _med = cond[genome]
            microhab = st.lower()
        else:
            microhab = "unknown"
    else:  # MAG: parse from key
        m = mag_hab_re.search(key)
        if m:
            sitecode, habcode = m.group(1), m.group(2)
            env_sample = f"{sitecode}-{habcode}"
            microhab = hab_from_code(habcode)
        else:
            microhab = "unknown"
    d = dem.get(key, {})
    has_model = "yes" if key in model_keys else "no"
    model_path = f"{GAP}/{key}/{key}-filled.xml" if key in model_keys else ""
    cls = d.get("cls", "")
    flagvals = [d.get(fl, "") for fl in FLAGS[2:]]
    rows.append([key, genome, source, site, microhab, env_sample, taxon, cls,
                 faa, has_model, model_path] + flagvals)

with open(os.path.join(WD, "crosswalk.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(out_cols)
    w.writerows(rows)

# summary
n = len(rows)
nmodel = sum(1 for r in rows if r[9] == "yes")
print(f"crosswalk.tsv written: {n} genomes, {nmodel} with metabolic models")
from collections import Counter
print("by source:", dict(Counter(r[2] for r in rows)))
print("by site:", dict(Counter(r[3] for r in rows)))
print("by site x microhabitat:")
for (s, h), c in sorted(Counter((r[3], r[4]) for r in rows).items()):
    print(f"   {s}\t{h}\t{c}")
# genera of interest for #5
print("strain-pangenome candidates:")
for g in ["Salinivibrio", "Halomonas", "Vreelandella", "Idiomarina", "Marinobacter"]:
    c = sum(1 for r in rows if g.lower() in r[6].lower())
    print(f"   {g}: {c}")
