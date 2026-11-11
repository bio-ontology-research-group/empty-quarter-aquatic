#!/usr/bin/env python3
"""Gene counts of the CBB operon and [NiFe]-hydrogenase region on MR60-2 contig_3 (Prokka map from
53_replicon_summary.py), and the metaMDBG header coverages of EQ60_MAG03 ctg1401 / ctg1408 in the package FASTA.
CBB operon: from the LysR regulator immediately upstream of fbp to rpe. Hydrogenase region: the CDS after rpe
up to and including hupR1.
Usage: 54_replicon_regions.py RESULTS_DIR [PKG_ROOT]"""
import csv, gzip, json, re, sys
from pathlib import Path
R = Path(sys.argv[1]); PKG = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).resolve().parents[3]
g = list(csv.DictReader(open(R / "replicon/replicon_genes_MR60-2.tsv"), delimiter="\t"))
i_fbp = next(i for i, x in enumerate(g) if x["gene"] == "fbp")
i_reg = i_fbp - 1                       # LysR-family regulator (Prokka names it cmpR; cbbR in the manuscript)
i_rpe = next(i for i, x in enumerate(g) if x["gene"] == "rpe" and i > i_fbp)
i_hup = next(i for i, x in enumerate(g) if x["gene"] == "hupR1" and i > i_rpe)
cbbm = next(x for x in g if x["gene"] == "cbbM")
res = {"cbb_region": [g[i_reg]["start"], g[i_rpe]["end"]], "cbb_region_cds": i_rpe - i_reg + 1,
       "cbb_region_genes": [x["gene"] or x["product"] for x in g[i_reg:i_rpe + 1]],
       "hydrogenase_region": [g[i_rpe + 1]["start"], g[i_hup]["end"]], "hydrogenase_region_cds": i_hup - i_rpe,
       "hydrogenase_region_genes": [x["gene"] or x["product"] for x in g[i_rpe + 1:i_hup + 1]],
       "supercluster_kb": round((int(g[i_hup]["end"]) - int(g[i_reg]["start"]) + 1) / 1000, 1),
       "cbbM_start_kb": round(int(cbbm["start"]) / 1000, 1),
       "regulator_upstream_of_fbp": g[i_reg]["gene"] + " " + g[i_reg]["product"]}
(R / "replicon/replicon_regions.json").write_text(json.dumps(res, indent=1) + "\n")
hdr = {}
with gzip.open(PKG / "data/genomes/METAMDBG-CONCOCT-60-WR1_4.fa.gz", "rt") as fh:
    for l in fh:
        if l.startswith(">"):
            m = re.match(r">(\S+).*coverage=([\d.]+)", l)
            if m: hdr[m.group(1)] = float(m.group(2))
(R / "replicon/mag03_header_coverage.json").write_text(json.dumps(hdr, indent=1) + "\n")
print(json.dumps(res, indent=1)); print(hdr)
