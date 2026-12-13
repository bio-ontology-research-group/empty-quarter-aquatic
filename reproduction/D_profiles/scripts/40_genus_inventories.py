#!/usr/bin/env python3
"""Genus presence/absence per sample for ES (16S amplicons), IC (isolates) and EC (enrichment metagenomes),
harmonised to GTDB R226 genus names, and the Table 2 counts.
usage: 40_genus_inventories.py [package_root]   (reads reproduction/D_profiles/results, writes there)"""
import csv, sys, collections
from pathlib import Path
import openpyxl
ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[3]
RES = ROOT / "reproduction/D_profiles/results"
m = {r["ncbi_genus"]: r for r in csv.DictReader(open(RES / "ncbi_to_gtdb_genus.tsv"), delimiter="\t")}
gtdb_phylum = {r["gtdb_genus"]: r["gtdb_phylum"] for r in m.values()}
rows = []          # method, site, sample, genus, phylum
dropped = collections.Counter()
# One sample name per water or sediment sample across the three workflows. The two EC libraries of 59-SR1
# (70 and 150 g/L NaCl) are pooled; the Site 60 mud sample is labelled MD1 in the EC library sheet and
# MD2 in the amplicon and isolate sheets.
def canon(s):
    s = s.split("_", 1)[1] if s[:2].isdigit() and s[2] == "_" else s
    s = s.replace("-MR-", "-").replace("-70", "").replace("-150", "")
    return "60-MD1" if s in ("60-MD1", "60-MD2") else s
# EC: Bracken genus estimates > 0
for d in sorted((RES / "kraken").iterdir()):
    for r in csv.DictReader(open(d / "bracken.genus.tsv"), delimiter="\t"):
        if int(r["new_est_reads"]) <= 0: continue
        g = m.get(r["name"])
        if not g: dropped["EC:" + d.name] += 1; continue
        rows.append(("EC", "S59" if "_59-" in d.name else "S60", canon(d.name), g["gtdb_genus"], g["gtdb_phylum"]))
# IC: Sanger 16S genus of every purified isolate (Table S6), mapped to the GTDB genus name. One naming
# source is used for all isolates so that an organism is not counted under two names.
ws = openpyxl.load_workbook(ROOT / "Supplementary_Tables_S1_to_S15.xlsx", read_only=True)["Table S6"]
it = ws.iter_rows(min_row=3, values_only=True); h = list(next(it))
for r in it:
    if not r[h.index("isolate name")]: continue
    name = str(r[h.index("Scientific Name")]).split()[0]; smp = str(r[h.index("isolate origin")])
    g = m.get(name)
    if not g: dropped["IC:" + name] += 1; continue
    rows.append(("IC", "S59" if smp.startswith("59") else "S60", canon(smp), g["gtdb_genus"], g["gtdb_phylum"]))
# ES: ASV table with GTDB taxonomy (written by 30_es_genus_table.py)
es = RES / "es_genus_counts.tsv"
if es.exists():
    for r in csv.DictReader(open(es), delimiter="\t"):
        if int(r["reads"]) > 0: rows.append(("ES", "S59" if r["sample"].startswith("59") else "S60", r["sample"], r["genus"], r["phylum"]))
        gtdb_phylum.setdefault(r["genus"], r["phylum"])
rows = sorted(set(rows))
with open(RES / "genus_presence.tsv", "w") as f:
    f.write("method\tsite\tsample\tgenus\tphylum\n"); f.writelines("\t".join(x) + "\n" for x in rows)
with open(RES / "names_not_in_gtdb.tsv", "w") as f:
    f.write("source\tn_names\n"); f.writelines(f"{k}\t{v}\n" for k, v in sorted(dropped.items()))
G = collections.defaultdict(set); P = {}
for meth, site, smp, g, ph in rows: G[(meth, site)].add(g); P[g] = ph
out = [("quantity", "S59", "S60")]
def both(f): return tuple(str(f(s)) for s in ("S59", "S60"))
ph = lambda meth, s: {P[g] for g in G[(meth, s)]}
for meth in ("ES", "IC", "EC"):
    out.append((f"{meth} genera",) + both(lambda s: len(G[(meth, s)])))
    out.append((f"{meth} phyla",) + both(lambda s: len(ph(meth, s))))
out.append(("ES and EC shared genera",) + both(lambda s: len(G[("ES", s)] & G[("EC", s)])))
out.append(("ES and EC shared genera not in IC",) + both(lambda s: len((G[("ES", s)] & G[("EC", s)]) - G[("IC", s)])))
out.append(("EC genera absent from ES",) + both(lambda s: len(G[("EC", s)] - G[("ES", s)])))
out.append(("EC-exclusive fraction",) + both(lambda s: f"{len(G[('EC', s)] - G[('ES', s)]) / max(1, len(G[('EC', s)])):.3f}"))
out.append(("EC enriched-genus ratio to ES",) + both(lambda s: f"{len(G[('EC', s)] - G[('ES', s)]) / max(1, len(G[('ES', s)])):.2f}"))
for meth in ("IC", "EC"):
    out.append((f"{meth} recall of ES genera",) + both(lambda s: f"{len(G[(meth, s)] & G[('ES', s)]) / max(1, len(G[('ES', s)])):.3f}"))
    out.append((f"{meth} genera absent from ES",) + both(lambda s: len(G[(meth, s)] - G[("ES", s)])))
phyla = sorted({P[g] for k in G for g in G[k]})
for p in phyla:
    for meth in ("ES", "IC", "EC"):
        out.append((f"{p} genera, {meth}",) + both(lambda s: sum(1 for g in G[(meth, s)] if P[g] == p)))
    out.append((f"{p} genera, EC only (absent from ES)",) + both(lambda s: sum(1 for g in G[("EC", s)] - G[("ES", s)] if P[g] == p)))
with open(RES / "table2_counts.tsv", "w") as f: f.writelines("\t".join(x) + "\n" for x in out)
# Venn sectors per site and per sample (Fig. 2c, Fig. S4) and per-sample recall and enriched-genus ratio (Fig. 2a,b)
S = collections.defaultdict(set)
for meth, site, smp, g, _ in rows: S[(meth, smp)].add(g)
def sectors(es, ic, ec):
    return [len(es - ic - ec), len(ic - es - ec), len(ec - es - ic), len((es & ic) - ec), len((es & ec) - ic), len((ic & ec) - es), len(es & ic & ec)]
with open(RES / "venn_counts.tsv", "w") as f:
    f.write("unit\tES_only\tIC_only\tEC_only\tES_IC\tES_EC\tIC_EC\tall_three\n")
    for s in ("S59", "S60"): f.write(s + "\t" + "\t".join(map(str, sectors(G[("ES", s)], G[("IC", s)], G[("EC", s)]))) + "\n")
    for smp in sorted({k[1] for k in S}): f.write(smp + "\t" + "\t".join(map(str, sectors(S[("ES", smp)], S[("IC", smp)], S[("EC", smp)]))) + "\n")
with open(RES / "per_sample_metrics.tsv", "w") as f:
    f.write("site\tsample\tmethod\tgenera\tES_genera\trecall\tenriched_ratio\n")
    for (meth, smp), gs in sorted(S.items()):
        es = S.get(("ES", smp), set())
        if meth == "ES" or not es: continue
        f.write(f"S{smp[:2]}\t{smp}\t{meth}\t{len(gs)}\t{len(es)}\t{len(gs & es) / len(es):.4f}\t{len(gs - es) / len(es):.4f}\n")
for x in out[:14]: print(*x, sep="\t")
