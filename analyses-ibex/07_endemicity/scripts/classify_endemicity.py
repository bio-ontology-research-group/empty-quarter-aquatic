#!/usr/bin/env python3
"""Classify the 211 EQ genomes into cosmopolitan / regional / endemic-candidate from skani best hits.

skani search/dist output columns (tab):
  Ref_file  Query_file  ANI  Align_fraction_ref  Align_fraction_query  Ref_name  Query_name

For each query genome we keep the best (highest-ANI) reference hit across the comparison set.
Bins (per query, using best-hit ANI; AF must be >= AF_MIN to count as a species-level match):
  cosmopolitan      : best ANI >= 95 and best-hit AF >= 30   (same species exists in global catalog)
  regional/related  : 80 <= best ANI < 95  (or ANI>=95 but AF<30 = partial)
  endemic-candidate : best ANI < 80 OR no hit at all
"""
import csv, sys, os
from collections import defaultdict

import os
for _v in ('EQ_WORK_DIR',):
    if _v not in os.environ:
        raise SystemExit(f"set environment variable {_v} (see analyses-ibex/env.example.sh)")
WD = os.path.expandvars("${EQ_WORK_DIR}/07_endemicity")
SKANI = os.path.join(WD, "results", "eq_vs_gtdb226.tsv")
CW = os.path.join(WD, "scripts", "crosswalk.tsv")
AF_MIN = 30.0          # alignment fraction (query) threshold for a real species match
COSMO = 95.0
REGION_LO = 80.0

# query basename (no .fasta) -> catalog_key
def base_key(path):
    b = os.path.basename(path)
    for ext in (".fasta", ".fa", ".fna", ".fasta.gz"):
        if b.endswith(ext):
            b = b[: -len(ext)]
            break
    return b

# load crosswalk: catalog_key -> (genome, source, site, gtdb_taxon, class)
meta = {}
with open(CW) as f:
    r = csv.DictReader(f, delimiter="\t")
    for row in r:
        meta[row["catalog_key"]] = row

# parse skani: best hit (max ANI; tie-break max AF_query) per query
best = {}   # key -> (ani, af_q, ref_name)
with open(SKANI) as f:
    header = f.readline().rstrip("\n").split("\t")
    # locate columns robustly
    def idx(*names):
        for n in names:
            if n in header:
                return header.index(n)
        return None
    iA = idx("ANI")
    iAFq = idx("Align_fraction_query")
    iQ = idx("Query_file")
    iRname = idx("Ref_name")
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) <= max(iA, iAFq, iQ):
            continue
        try:
            ani = float(p[iA]); afq = float(p[iAFq])
        except ValueError:
            continue
        key = base_key(p[iQ])
        cur = best.get(key)
        if cur is None or ani > cur[0] or (ani == cur[0] and afq > cur[1]):
            best[key] = (ani, afq, p[iRname] if iRname is not None and len(p) > iRname else "")

# classify all 211
def classify(key):
    if key not in best:
        return "endemic", 0.0, 0.0, ""
    ani, afq, ref = best[key]
    if ani >= COSMO and afq >= AF_MIN:
        return "cosmopolitan", ani, afq, ref
    if ani >= REGION_LO:
        return "regional", ani, afq, ref
    return "endemic", ani, afq, ref

rows = []
for key, m in meta.items():
    cls, ani, afq, ref = classify(key)
    rows.append({
        "catalog_key": key, "genome": m["genome"], "source": m["source"],
        "site": m["site"], "gtdb_taxon": m["gtdb_taxon"], "class": m.get("class", ""),
        "best_ani": f"{ani:.2f}", "best_af_query": f"{afq:.1f}",
        "best_ref": ref, "endemicity": cls,
    })

os.makedirs(os.path.join(WD, "results"), exist_ok=True)
out = os.path.join(WD, "results", "endemicity_per_genome.tsv")
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
    w.writeheader(); w.writerows(rows)

# summaries
def summarize(label, subset):
    n = len(subset)
    c = sum(1 for r in subset if r["endemicity"] == "cosmopolitan")
    g = sum(1 for r in subset if r["endemicity"] == "regional")
    e = sum(1 for r in subset if r["endemicity"] == "endemic")
    nohit = sum(1 for r in subset if r["catalog_key"] not in best)
    anis = [float(r["best_ani"]) for r in subset if r["catalog_key"] in best]
    med = sorted(anis)[len(anis)//2] if anis else 0.0
    print(f"{label:18s} n={n:3d}  cosmo={c:3d} ({100*c/n:4.1f}%)  "
          f"regional={g:3d} ({100*g/n:4.1f}%)  endemic={e:3d} ({100*e/n:4.1f}%)  "
          f"no_global_hit={nohit:3d}  no>=95%match={n-c} ({100*(n-c)/n:4.1f}%)  medANI={med:.1f}")

print(f"\n# Endemicity classification, {len(rows)} EQ genomes vs GTDB r226 ({sum(1 for _ in open(os.path.join(WD,'scripts','gtdb226_ref_paths.txt')))} species reps)")
print(f"# bins: cosmopolitan ANI>={COSMO} & AF>={AF_MIN}; regional {REGION_LO}-{COSMO}; endemic <{REGION_LO} or no hit\n")
summarize("ALL", rows)
print()
for s in ("S59", "S60"):
    summarize(f"site {s}", [r for r in rows if r["site"] == s])
print()
for src in ("WGS", "MAG"):
    summarize(f"source {src}", [r for r in rows if r["source"] == src])
print()
for s in ("S59", "S60"):
    for src in ("WGS", "MAG"):
        summarize(f"{s} {src}", [r for r in rows if r["site"] == s and r["source"] == src])

# write summary table
with open(os.path.join(WD, "results", "endemicity_summary.txt"), "w") as f:
    import io, contextlib
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        print(f"# Endemicity classification, {len(rows)} EQ genomes vs GTDB r226")
        summarize("ALL", rows)
        for s in ("S59", "S60"):
            summarize(f"site {s}", [r for r in rows if r["site"] == s])
        for src in ("WGS", "MAG"):
            summarize(f"source {src}", [r for r in rows if r["source"] == src])
    f.write(buf.getvalue())
print(f"\nwrote {out}")
