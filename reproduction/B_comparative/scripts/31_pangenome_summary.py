#!/usr/bin/env python3
"""Summarise the within-genus pangenomes written by 30_pangenome.sbatch.

For every genus and run (panaroo, roary_new, roary_origgff, and the original roary output if given):
  * family counts: core (>= 90% of genomes; Methods), core95 (>= 95%), shell (15% to < 90%), cloud (< 15%);
  * per-genome carriage of the target genes of Fig. 6c and the pangenome paragraph
    (recA, lexA, dinB, umuC, umuD, imuA, imuB, ectA, ectB, ectC, plus ectD and mukB for context):
    a genome carries a gene if any gene family whose gene name (suffix _N removed) is the target, or whose
    annotation matches the target's product pattern from analyses-ibex/05_strain_pangenome/04_postprocess.py,
    has an entry for that genome. The fraction of genomes is reported; this is the quantity behind
    statements such as "in every member genome".

Usage: 31_pangenome_summary.py --work30 DIR [--orig-root DIR] --out DIR
"""
import argparse, csv, re, json
from pathlib import Path

GENERA = ["Salinivibrio", "Idiomarina", "Halomonas", "Vreelandella", "Marinobacter"]
PATTERNS = {
    "recA": r"\brecA\b|protein RecA", "lexA": r"\blexA\b|LexA repressor",
    "dinB": r"\bdinB\b|DNA polymerase IV", "umuC": r"\bumuC\b|UmuC", "umuD": r"\bumuD\b|UmuD",
    "imuA": r"\bimuA\b|ImuA", "imuB": r"\bimuB\b|ImuB",
    "ectA": r"\bectA\b|diaminobutyrate.*acetyltransferase|L-2,4-diaminobutyric acid acetyltransferase",
    "ectB": r"\bectB\b|diaminobutyrate.*transaminase|Diaminobutyrate--2-oxoglutarate transaminase",
    "ectC": r"\bectC\b|ectoine synthase", "ectD": r"\bectD\b|ectoine hydroxylase|ectoine dioxygenase",
    "mukB": r"\bmukB\b|Chromosome partition protein MukB",
}

def read_gpa(path):
    with open(path, newline="") as fh:
        rd = csv.reader(fh); h = next(rd)
        start = 14 if "No. isolates" in h else 3
        genomes = h[start:]
        fams = []
        for row in rd:
            names = {row[0]} | (set(row[1].split(";")) if start == 3 and len(row) > 1 else set())
            names = {re.sub(r"_\d+$", "", n) for n in names if n}
            present = {genomes[i] for i, c in enumerate(row[start:start + len(genomes)]) if c.strip()}
            fams.append((names, row[2] if len(row) > 2 else "", present))
    return genomes, fams

def summarise(path):
    genomes, fams = read_gpa(path)
    n = len(genomes)
    fr = [len(p) / n for _, _, p in fams]
    counts = {"genomes": n, "families": len(fams), "core90": sum(f >= 0.9 for f in fr),
              "core95": sum(f >= 0.95 for f in fr), "shell15_90": sum(0.15 <= f < 0.9 for f in fr),
              "cloud_lt15": sum(f < 0.15 for f in fr)}
    genes = {}
    for tgt, pat in PATTERNS.items():
        rx = re.compile(pat, re.I)
        carriers = set()
        for names, ann, present in fams:
            if tgt in names or rx.search(ann):
                carriers |= present
        genes[tgt] = {"n_genomes": len(carriers), "fraction": round(len(carriers) / n, 3)}
    return counts, genes

ap = argparse.ArgumentParser()
ap.add_argument("--work30", type=Path, required=True)
ap.add_argument("--orig-root", type=Path, help="original 05_strain_pangenome directory (<genus>/roary/)")
ap.add_argument("--out", type=Path, required=True)
a = ap.parse_args()
res, crow, grow = {}, [], []
for g in GENERA:
    runs = {"panaroo": a.work30 / g / "panaroo/gene_presence_absence.csv",
            "roary_new": a.work30 / g / "roary_new/gene_presence_absence.csv",
            "roary_origgff": a.work30 / g / "roary_origgff/gene_presence_absence.csv"}
    if a.orig_root:
        runs["original_roary"] = a.orig_root / g / "roary/gene_presence_absence.csv"
    for run, p in runs.items():
        if not p.exists():
            continue
        counts, genes = summarise(p)
        res[f"{g}:{run}"] = {"counts": counts, "genes": genes}
        crow.append({"genus": g, "run": run, **counts})
        for t, v in genes.items():
            grow.append({"genus": g, "run": run, "gene": t, **v})
a.out.mkdir(parents=True, exist_ok=True)
for name, rows in (("pangenome_counts.tsv", crow), ("pangenome_target_genes.tsv", grow)):
    with open(a.out / name, "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
(a.out / "pangenome_summary.json").write_text(json.dumps(res, indent=1) + "\n")
for r in crow:
    print(r)
