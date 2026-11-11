#!/usr/bin/env python3
"""Summarise 51_replicon.sbatch outputs (the MR60-2 / MR60-28 / EQ60_MAG03 replicon and EQ60_MAG40 ctg8311).

Usage: 53_replicon_summary.py --work51 DIR --out DIR
Writes replicon_summary.json and replicon_genes_MR60-2.tsv (Prokka gene map of MR60-2 contig_3).
"""
import argparse, collections, csv, json, re
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("--work51", type=Path, required=True)
ap.add_argument("--out", type=Path, required=True)
a = ap.parse_args(); W = a.work51
G = ["MR60-2", "MR60-28", "EQ60_MAG03", "EQ60_MAG40"]
res = {}

lens = {}
for l in open(W / "contig_lengths_orfs.tsv"):
    g, n, orfs = l.split()
    lens[g] = int(n); res.setdefault("contigs", {})[g] = {"length_bp": int(n), "package_orfs": int(orfs)}

def paf(f):
    rows = []
    for l in open(f):
        p = l.rstrip("\n").split("\t")
        rows.append({"q": p[0], "qlen": int(p[1]), "qs": int(p[2]), "qe": int(p[3]), "strand": p[4], "t": p[5],
                     "tlen": int(p[6]), "ts": int(p[7]), "te": int(p[8]), "match": int(p[9]), "alen": int(p[10]),
                     "mapq": int(p[11]), "tp": next((x[5:] for x in p[12:] if x.startswith("tp:A:")), "")})
    return rows

pw = {}
for q in G:
    for t in G[:3]:
        f = W / f"aln_{q}_vs_{t}.paf"
        if q == t or not f.exists():
            continue
        rows = [r for r in paf(f) if r["tp"] == "P"]
        pw[f"{q}_vs_{t}"] = {"primary_blocks": len(rows), "query_bases_aligned": sum(r["qe"] - r["qs"] for r in rows),
                             "matches": sum(r["match"] for r in rows), "alignment_columns": sum(r["alen"] for r in rows),
                             "identity": round(sum(r["match"] for r in rows) / max(1, sum(r["alen"] for r in rows)), 6),
                             "query_fraction": round(sum(r["qe"] - r["qs"] for r in rows) / lens[q], 4),
                             "strands": sorted({r["strand"] for r in rows}),
                             "blocks": [(r["qs"], r["qe"], r["strand"], r["ts"], r["te"]) for r in sorted(rows, key=lambda r: r["qs"])]}
res["pairwise"] = pw

# Prokka gene map
def gff(f):
    genes = []
    for l in open(f):
        if l.startswith("##FASTA"):
            break
        if l.startswith("#"):
            continue
        p = l.rstrip("\n").split("\t")
        if len(p) < 9 or p[2] != "CDS":
            continue
        at = dict(x.split("=", 1) for x in p[8].split(";") if "=" in x)
        genes.append({"start": int(p[3]), "end": int(p[4]), "strand": p[6], "gene": at.get("gene", ""), "product": at.get("product", "")})
    return genes

CBB = ["cbbR", "fbp", "prkB", "tktB", "pgk", "fbaA", "cbbM", "rpe"]
HYD = r"^(hup|hya|hyb|hox|hyp|hyd)"
gmap = {}
for g in G:
    f = W / f"prokka_{g}" / f"{g}.gff"
    if not f.exists():
        continue
    genes = gff(f); gmap[g] = genes
    names = [re.sub(r"_\d+$", "", x["gene"]) for x in genes]
    cbbm = [x for x in genes if re.search(r"ribulose.bisphosphate carboxylase", x["product"], re.I) and "small" not in x["product"].lower()]
    hyd = [x for x, n in zip(genes, names) if re.match(HYD, n) or re.search(r"hydrogenase", x["product"], re.I)]
    entry = {"n_cds_prokka": len(genes), "rubisco_large_genes": [(x["start"], x["end"], x["gene"], x["product"]) for x in cbbm],
             "hydrogenase_related_genes": len(hyd)}
    if hyd:
        entry["hydrogenase_span_bp"] = (min(x["start"] for x in hyd), max(x["end"] for x in hyd))
    # CBB operon: the gene names found within 15 kb of cbbM
    if cbbm:
        c = cbbm[0]["start"]
        near = [x for x in genes if abs(x["start"] - c) < 15000]
        entry["named_genes_within_15kb_of_rubisco"] = [(x["start"], x["gene"] or "-", x["product"][:50]) for x in near]
        entry["cbb_operon_names_found"] = [n for n in CBB if any(re.sub(r"_\d+$", "", x["gene"]) == n for x in near)]
    res.setdefault("prokka", {})[g] = entry
a.out.mkdir(parents=True, exist_ok=True)
if "MR60-2" in gmap:
    with open(a.out / "replicon_genes_MR60-2.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=["start", "end", "strand", "gene", "product"], delimiter="\t"); w.writeheader(); w.writerows(gmap["MR60-2"])

# KOfam (significant assignments, '*' in the first column)
kos = collections.defaultdict(set); k01601 = {}
f = W / "kofam_replicon.tsv"
if f.exists():
    for l in open(f):
        if not l.startswith("*"):
            continue
        p = l.rstrip("\n").split("\t")
        g = p[1].split("|")[0]; kos[g].add(p[2])
        if p[2] == "K01601":
            k01601[g] = p[5]
res["kofam"] = {"kos_per_replicon": {g: len(v) for g, v in kos.items()},
                "kos_shared_by_MR60-2_MR60-28_EQ60_MAG03": len(kos["MR60-2"] & kos["MR60-28"] & kos["EQ60_MAG03"]),
                "K01601_evalue": k01601}
res["rbh"] = {f.stem: sum(1 for _ in open(f)) for f in sorted(W.glob("rbh_*.tsv"))}
# MMseqs2 easy-rbh default columns: query target fident alnlen mismatch gapopen qstart qend tstart tend evalue bits
res["rbh_fident_ge0.9"] = {f.stem: sum(1 for l in open(f) if float(l.split("\t")[2]) >= 0.9) for f in sorted(W.glob("rbh_*.tsv"))}

# depth: replicon contig vs largest (chromosome) contig
ctg = {"MR60-2": "contig_3", "MR60-28": "contig_1", "EQ60_MAG03": "ctg1401"}
dep = {}
for g in ctg:
    f = W / f"coverage_{g}.tsv"
    if not f.exists():
        continue
    rows = list(csv.DictReader(open(f), delimiter="\t"))
    chrom = max(rows, key=lambda r: int(r["endpos"]))
    rep = next(r for r in rows if r["#rname"] == ctg[g])
    dep[g] = {"replicon_meandepth": round(float(rep["meandepth"]), 1), "chromosome_contig": chrom["#rname"],
              "chromosome_meandepth": round(float(chrom["meandepth"]), 1),
              "junction_spanning_reads": int(open(W / f"junction_reads_{g}.txt").read().strip() or 0) if (W / f"junction_reads_{g}.txt").exists() else None}
res["depth"] = dep

rak = {}
for g in ("MR60-2", "MR60-28"):
    f = W / f"{g}_vs_rakpr.paf"
    if f.exists():
        rows = paf(f)
        rak[g] = {"alignments": [(r["t"], r["tlen"], r["qs"], r["qe"], r["ts"], r["te"], r["match"], r["alen"], r["tp"]) for r in rows],
                  "target_contigs": sorted({(r["t"], r["tlen"]) for r in rows}),
                  "sum_query_aligned": sum(r["qe"] - r["qs"] for r in rows), "sum_matches": sum(r["match"] for r in rows),
                  "sum_alignment_columns": sum(r["alen"] for r in rows)}
res["rakpr"] = rak
a.out.mkdir(parents=True, exist_ok=True)
(a.out / "replicon_summary.json").write_text(json.dumps(res, indent=1) + "\n")
print(json.dumps({k: v for k, v in res.items() if k != "prokka"}, indent=1)[:6000])
for g, e in res.get("prokka", {}).items():
    print(g, {k: v for k, v in e.items() if k != "named_genes_within_15kb_of_rubisco"})
