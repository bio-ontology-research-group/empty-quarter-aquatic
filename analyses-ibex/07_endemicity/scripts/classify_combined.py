#!/usr/bin/env python3
"""Combined endemicity classification of the 211 EQ genomes vs the global pool (GTDB r226 + GEM).

For each query genome, take the single best hit (highest ANI; tie-break highest query AF)
across whichever skani outputs are present, recording the catalog that supplied it.

skani columns: Ref_file Query_file ANI Align_fraction_ref Align_fraction_query Ref_name Query_name

Bins (per query, best-hit ANI; species-level match needs query AF >= AF_MIN):
  cosmopolitan      : ANI >= 95 and AF >= AF_MIN  (same species exists in a global catalog)
  regional/related  : 80 <= ANI < 95              (related but distinct species)
  endemic-candidate : ANI < 80 OR no hit          (no close global relative)
"""
import csv, os, sys
import os
for _v in ('EQ_WORK_DIR',):
    if _v not in os.environ:
        raise SystemExit(f"set environment variable {_v} (see analyses-ibex/env.example.sh)")
WD = os.path.expandvars("${EQ_WORK_DIR}/07_endemicity")
CW = os.path.join(WD, "scripts", "crosswalk.tsv")
SOURCES = [("GTDB_r226", os.path.join(WD, "results", "eq_vs_gtdb226.tsv")),
           ("GEM",       os.path.join(WD, "results", "eq_vs_gem.tsv"))]
AF_MIN = 30.0; COSMO = 95.0; REGION_LO = 80.0

def base_key(path):
    b = os.path.basename(path)
    for ext in (".fasta", ".fa", ".fna.gz", ".fna", ".fasta.gz"):
        if b.endswith(ext):
            return b[:-len(ext)]
    return b

meta = {}
with open(CW) as f:
    for row in csv.DictReader(f, delimiter="\t"):
        meta[row["catalog_key"]] = row

# best[key] = (ani, afq, ref_name, catalog)
best = {}
present = []
for cat, path in SOURCES:
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        continue
    present.append(cat)
    with open(path) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        iA = hdr.index("ANI"); iAFq = hdr.index("Align_fraction_query")
        iQ = hdr.index("Query_file")
        iR = hdr.index("Ref_name") if "Ref_name" in hdr else None
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) <= iAFq: continue
            try: ani = float(p[iA]); afq = float(p[iAFq])
            except ValueError: continue
            key = base_key(p[iQ])
            ref = p[iR] if iR is not None and len(p) > iR else ""
            cur = best.get(key)
            if cur is None or ani > cur[0] or (ani == cur[0] and afq > cur[1]):
                best[key] = (ani, afq, ref, cat)

def classify(key):
    if key not in best: return "endemic", 0.0, 0.0, "", "none"
    ani, afq, ref, cat = best[key]
    if ani >= COSMO and afq >= AF_MIN: return "cosmopolitan", ani, afq, ref, cat
    if ani >= REGION_LO: return "regional", ani, afq, ref, cat
    return "endemic", ani, afq, ref, cat

rows = []
for key, m in meta.items():
    cls, ani, afq, ref, cat = classify(key)
    rows.append({"catalog_key": key, "genome": m["genome"], "source": m["source"],
                 "site": m["site"], "gtdb_taxon": m["gtdb_taxon"], "class": m.get("class", ""),
                 "best_ani": f"{ani:.2f}", "best_af_query": f"{afq:.1f}",
                 "best_hit_catalog": cat, "best_ref": ref, "endemicity": cls})

out = os.path.join(WD, "results", "endemicity_per_genome.tsv")
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
    w.writeheader(); w.writerows(rows)

lines = []
def summarize(label, subset):
    n = len(subset)
    c = sum(1 for r in subset if r["endemicity"] == "cosmopolitan")
    g = sum(1 for r in subset if r["endemicity"] == "regional")
    e = sum(1 for r in subset if r["endemicity"] == "endemic")
    nohit = sum(1 for r in subset if r["catalog_key"] not in best)
    anis = sorted(float(r["best_ani"]) for r in subset if r["catalog_key"] in best)
    med = anis[len(anis)//2] if anis else 0.0
    lines.append(f"{label:14s} n={n:3d}  cosmo={c:3d} ({100*c/n:4.1f}%)  region={g:3d} ({100*g/n:4.1f}%)  "
                 f"endemic={e:3d} ({100*e/n:4.1f}%)  no_hit={nohit:3d}  no>=95%match={n-c} ({100*(n-c)/n:4.1f}%)  medANI={med:.1f}")

ngref = 0
gp = os.path.join(WD, "scripts", "gtdb226_ref_paths.txt")
if os.path.exists(gp): ngref = sum(1 for _ in open(gp))
ngem = 0
gemp = os.path.join(WD, "scripts", "gem_ref_paths.txt")
if os.path.exists(gemp): ngem = sum(1 for _ in open(gemp))
lines.append(f"# Endemicity of {len(rows)} EQ aquatic genomes vs global pool: {', '.join(present) if present else 'NONE'}")
lines.append(f"#   GTDB r226 species reps={ngref}, GEM MAGs={ngem}")
lines.append(f"# bins: cosmopolitan ANI>={COSMO} & query-AF>={AF_MIN}; regional {REGION_LO}-{COSMO}; endemic <{REGION_LO}/no hit")
lines.append("")
summarize("ALL", rows)
for s in ("S59", "S60"): summarize(f"site {s}", [r for r in rows if r["site"] == s])
for src in ("WGS", "MAG"): summarize(f"source {src}", [r for r in rows if r["source"] == src])
for s in ("S59", "S60"):
    for src in ("WGS", "MAG"):
        summarize(f"{s} {src}", [r for r in rows if r["site"] == s and r["source"] == src])
# best-hit catalog provenance among non-endemic
prov = {}
for r in rows:
    if r["endemicity"] != "endemic":
        prov[r["best_hit_catalog"]] = prov.get(r["best_hit_catalog"], 0) + 1
lines.append("")
lines.append(f"# best-hit catalog provenance (non-endemic genomes): {prov}")

txt = "\n".join(lines)
print(txt)
with open(os.path.join(WD, "results", "endemicity_summary.txt"), "w") as f:
    f.write(txt + "\n")
print(f"\nwrote {out}")
