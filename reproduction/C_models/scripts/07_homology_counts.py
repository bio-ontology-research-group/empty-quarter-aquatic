#!/usr/bin/env python3
"""Per-genome homology evidence for RuBisCO (EC 4.1.1.39), phosphoribulokinase (EC 2.7.1.19) and
nitrogenase (EC 1.18.6.1) in the gapsmith -all-Reactions.tbl files, to locate the source of the
Text S1 homology counts ("carboxylase by homology in 80 genomes", "nitrogenase-family homology hit in
134 genomes"), for which no archived script or table was found.

usage: 07_homology_counts.py MODELS_DIR MANIFEST OUT_TSV
For every genome and EC the script records whether any row has a DIAMOND hit (qseqid not NA),
a hit with status good_blast, a hit with status bad_blast, and the best bitscore.
"""
import csv, glob, os, sys

MD, MAN, OUT = sys.argv[1:4]
ECS = {"rubisco": "4.1.1.39", "prk": "2.7.1.19", "nitrogenase": "1.18.6.1"}
keys = []
for ln in open(MAN):
    c = ln.rstrip("\n").split("\t")
    if c and c[0] and c[0] not in [k for k, _ in keys]:
        keys.append((c[0], c[3]))
with open(OUT, "w") as fo:
    fo.write("key\tsite\t" + "\t".join(f"{n}_{x}" for n in ECS for x in ("anyhit", "good", "bad", "maxbits")) + "\n")
    for k, site in keys:
        p = glob.glob(os.path.join(MD, k, "*-all-Reactions.tbl"))
        if not p:
            continue
        ev = {n: [0, 0, 0, 0.0] for n in ECS}
        with open(p[0], encoding="utf-8", errors="replace") as f:
            h = f.readline().rstrip("\n").split("\t"); ix = {n: i for i, n in enumerate(h)}
            for ln in f:
                c = ln.rstrip("\n").split("\t")
                if len(c) <= ix["status"]:
                    continue
                ecs = set(c[ix["ec"]].replace("/", " ").split())
                for n, ec in ECS.items():
                    if ec in ecs:
                        q = c[ix["qseqid"]]
                        if q and q != "NA":
                            ev[n][0] = 1
                            try:
                                ev[n][3] = max(ev[n][3], float(c[ix["bitscore"]]))
                            except ValueError:
                                pass
                        st = c[ix["status"]]
                        if st == "good_blast": ev[n][1] = 1
                        if st == "bad_blast": ev[n][2] = 1
        fo.write(f"{k}\t{site}\t" + "\t".join("\t".join(str(x) for x in ev[n]) for n in ECS) + "\n")
print("wrote", OUT)
