#!/usr/bin/env python3
"""Classify each genome against GTDB R226 from the 40_endemicity.sbatch outputs.

Bins (as in analyses-ibex/07_endemicity/scripts/classify_endemicity.py):
  cosmopolitan: best-hit ANI >= 95 and query aligned fraction >= 30
  regional:     80 <= best-hit ANI (and not cosmopolitan)
  unmatched:    best-hit ANI < 80 or no hit
Three variants are written:
  qi      - skani --qi (each contig a query; best contig hit per genome; the original procedure)
  genome  - skani genome-level search (one ANI and query AF per genome)
  fastani - fastANI against the 10 best skani candidates (AF = matched fragments / query fragments)
Each is summarised over all 211 genomes and over the 210 of the original run (MR59-10 omitted).

Usage: 42_endemicity_summary.py --work40 DIR [--pkg PKG_ROOT] --out DIR
"""
import re, argparse, collections, csv, json, os
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("--work40", type=Path, required=True)
ap.add_argument("--pkg", type=Path, default=Path(__file__).resolve().parents[3])
ap.add_argument("--out", type=Path, required=True)
a = ap.parse_args()
gf = {r["catalog_key"]: r for r in csv.DictReader(open(a.pkg / "data/genome_files.tsv"), delimiter="\t")}

def key(path):
    return re.sub(re.escape(".fasta") + "$", "", os.path.basename(path))

def skani_best(f):
    best = {}
    for r in csv.DictReader(open(f), delimiter="\t"):
        k = key(r["Query_file"]); ani = float(r["ANI"]); af = float(r["Align_fraction_query"])
        cur = best.get(k)
        if cur is None or ani > cur[0] or (ani == cur[0] and af > cur[1]):
            best[k] = (ani, af, r["Ref_name"], r.get("Query_name", ""))
    return best

def fastani_best(f):
    best = {}
    for line in open(f):
        q, ref, ani, frag, tot = line.split("\t")[:5]
        k = key(q); ani = float(ani); af = 100 * int(frag) / int(tot)
        cur = best.get(k)
        if cur is None or ani > cur[0] or (ani == cur[0] and af > cur[1]):
            best[k] = (ani, af, os.path.basename(ref), "")
    return best

def classify(b):
    if b is None:
        return "unmatched"
    ani, af = b[0], b[1]
    if ani >= 95 and af >= 30:
        return "cosmopolitan"
    return "regional" if ani >= 80 else "unmatched"

variants = {"qi": skani_best(a.work40 / "skani_qi.tsv"), "genome": skani_best(a.work40 / "skani_genome.tsv")}
if (a.work40 / "fastani.tsv").exists():
    variants["fastani"] = fastani_best(a.work40 / "fastani.tsv")
rows, summary = [], {}
for k, r in gf.items():
    row = {"catalog_key": k, "genome": r["genome_id"], "source": r["genome_type"], "site": r["site"]}
    for v, best in variants.items():
        b = best.get(k)
        row[f"{v}_ani"] = f"{b[0]:.2f}" if b else "NA"
        row[f"{v}_af"] = f"{b[1]:.1f}" if b else "NA"
        row[f"{v}_class"] = classify(b)
        if v == "qi":
            row["qi_best_contig"] = b[3] if b else "NA"
    rows.append(row)
a.out.mkdir(parents=True, exist_ok=True)
with open(a.out / "endemicity_per_genome.tsv", "w") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
for v in variants:
    for label, sub in (("n211", rows), ("n210", [r for r in rows if r["genome"] != "MR59-10"])):
        d = {}
        for grp, rr in (("all", sub), ("S59", [r for r in sub if r["site"] == "S59"]), ("S60", [r for r in sub if r["site"] == "S60"]),
                        ("WGS", [r for r in sub if r["source"] == "WGS"]), ("MAG", [r for r in sub if r["source"] == "MAG"])):
            c = collections.Counter(r[f"{v}_class"] for r in rr)
            d[grp] = {"n": len(rr), "cosmopolitan": c["cosmopolitan"], "regional": c["regional"], "unmatched": c["unmatched"],
                      "no_species_match": len(rr) - c["cosmopolitan"],
                      "no_species_match_pct": round(100 * (len(rr) - c["cosmopolitan"]) / len(rr), 1)}
        summary[f"{v}_{label}"] = d
# genomes whose class changes between the original (qi) and genome-level procedure
summary["qi_vs_genome_changed"] = [(r["genome"], r["qi_class"], r["genome_class"], r["qi_ani"], r["qi_af"], r["genome_ani"], r["genome_af"])
                                   for r in rows if r["qi_class"] != r["genome_class"]]
(a.out / "endemicity_summary.json").write_text(json.dumps(summary, indent=1) + "\n")
for k, v in summary.items():
    if k != "qi_vs_genome_changed":
        print(k, v["all"], "S59", v["S59"]["no_species_match"], "S60", v["S60"]["no_species_match"])
print("changed qi->genome:", len(summary["qi_vs_genome_changed"]))
