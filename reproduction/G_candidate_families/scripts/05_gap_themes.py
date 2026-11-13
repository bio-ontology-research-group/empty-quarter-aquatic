#!/usr/bin/env python3
"""Per isolate genome and pathway theme: reactions with and without sequence support in the gapsmith
reaction table of its metabolic model. A theme is gap-flagged when unsupported reactions outnumber supported ones.
usage: 05_gap_themes.py MODEL_DIR genome_files.tsv out.tsv   (MODEL_DIR/<key>/<key>-all-Reactions.tbl)"""
import sys, csv, os, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from themes import theme_of_pathway
MD, GF, OUT = sys.argv[1:4]
with open(OUT, "w") as o:
    o.write("genome\ttheme\tsupported_reactions\tunsupported_reactions\tgap_flagged\n")
    for g in csv.DictReader(open(GF), delimiter="\t"):
        k = g["catalog_key"]; p = os.path.join(MD, k, f"{k}-all-Reactions.tbl")
        if g["genome_type"] != "WGS" or not os.path.exists(p): continue
        n = collections.defaultdict(lambda: [0, 0])
        with open(p) as f:
            h = f.readline().rstrip("\n").split("\t"); pi, si = h.index("pathway"), h.index("status")
            for line in f:
                c = line.rstrip("\n").split("\t")
                if len(c) <= max(pi, si): continue
                th = theme_of_pathway(c[pi])
                if not th: continue
                if c[si].strip() == "good_blast": n[th][0] += 1
                elif c[si].strip() in ("no_blast", "bad_blast", "no_seq_data"): n[th][1] += 1
        for th in sorted(n):
            good, gap = n[th]; o.write(f"{k}\t{th}\t{good}\t{gap}\t{int(gap > good)}\n")
