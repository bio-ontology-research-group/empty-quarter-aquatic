#!/usr/bin/env python3
"""Combine the Swiss-Prot and AFDB50 results per protein-family representative.
usage: 30_summarize.py F_structure_work_dir out_dir
Structural match: best Foldseek hit (by bit score) with sequence identity > 0.60 and query coverage > 0.80."""
import sys, gzip, glob, statistics, collections
from pathlib import Path
W, O = Path(sys.argv[1]), Path(sys.argv[2]); O.mkdir(parents=True, exist_ok=True)
summary = []; out = gzip.open(O / "representatives.tsv.gz", "wt")
out.write("set\trepresentative\tlength_aa\tswissprot_hit\tswissprot_identity\tafdb50_hit\tafdb50_identity\tafdb50_qcov\tclass\n")
for S in ("WGS", "MAG"):
    length = {}
    name = None
    for line in open(W / "cluster" / f"{S}_rep_seq.fasta"):
        if line[0] == ">": name = line[1:].split()[0]; length[name] = 0
        else: length[name] += len(line.strip().replace("*", ""))
    sp = {}
    for line in open(W / "sprot" / f"{S}.sprot.tsv"):
        f = line.split("\t"); sp.setdefault(f[0], (f[1], f[2]))
    st = {}; searched = set(); nchunk = 0
    for fn in sorted(glob.glob(str(W / "hits" / f"{S}_*.m8.gz"))):
        nchunk += 1
        for line in gzip.open(fn, "rt"):
            f = line.rstrip("\n").split("\t")
            if float(f[2]) > 0.60 and float(f[12]) > 0.80:
                if f[0] not in st or float(f[11]) > st[f[0]][3]: st[f[0]] = (f[1], f[2], f[12], float(f[11]))
    cls = collections.defaultdict(list)
    for r, L in length.items():
        c = ("both" if r in st else "sequence_only") if r in sp else ("structure_only" if r in st else "neither")
        cls[c].append(L)
        s = sp.get(r, ("", "")); t = st.get(r, ("", "", "", 0))
        out.write(f"{S}\t{r}\t{L}\t{s[0]}\t{s[1]}\t{t[0]}\t{t[1]}\t{t[2]}\t{c}\n")
    n = len(length)
    summary.append((S, "representatives", n, "")); summary.append((S, "foldseek_result_chunks", nchunk, ""))
    summary.append((S, "swissprot_matched", len(sp), f"{100*len(sp)/n:.1f}")); summary.append((S, "afdb50_matched", len(st), f"{100*len(st)/n:.1f}"))
    summary.append((S, "afdb50_distinct_targets", len({v[0] for v in st.values()}), ""))
    for c in ("both", "sequence_only", "structure_only", "neither"):
        v = cls[c]
        summary.append((S, c, len(v), f"{100*len(v)/n:.1f}"))
        if v:
            summary.append((S, c + "_median_length_aa", int(statistics.median(v)), ""))
            summary.append((S, c + "_fraction_ge_100aa", f"{100*sum(1 for x in v if x >= 100)/len(v):.1f}", ""))
    un = cls["structure_only"] + cls["neither"]
    summary.append((S, "swissprot_unmatched", len(un), f"{100*len(un)/n:.1f}"))
    summary.append((S, "structure_only_share_of_swissprot_unmatched", f"{100*len(cls['structure_only'])/max(1,len(un)):.1f}", ""))
out.close()
with open(O / "summary.tsv", "w") as f:
    f.write("set\tquantity\tvalue\tpercent\n"); f.writelines("\t".join(map(str, r)) + "\n" for r in summary)
print(open(O / "summary.tsv").read())
