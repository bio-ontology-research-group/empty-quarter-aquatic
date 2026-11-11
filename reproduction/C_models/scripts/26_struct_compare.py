#!/usr/bin/env python3
"""Compare the re-run ProstT5 + Foldseek AFDB50 hits of the sampled representatives with the archive.

usage: 26_struct_compare.py SAMPLE_TSV HITS_TSV OUT_DIR

SAMPLE_TSV: query, subset, archived_top1_target, length_aa (from 21_struct_sample.py)
HITS_TSV:   Foldseek convertalis output with columns
            query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,qcov,tcov,qlen,tlen (the ProstT5 query DB has no C-alpha coordinates, so prob/TM-score columns are unavailable)
Archived filter (Text S2): identity > 0.60 and query coverage > 0.80, top-ranked target.
Two readings are evaluated: A = the top-ranked hit (Foldseek order) must pass the filter;
B = the best-ranked hit among those passing the filter.
AFDB entry names are compared without the model-version suffix (archive: _v6) as well as verbatim.
Outputs: per_query.tsv and summary.tsv.
"""
import csv, os, re, sys
from collections import defaultdict

S, H, O = sys.argv[1:4]
os.makedirs(O, exist_ok=True)
sample = list(csv.DictReader(open(S), delimiter="\t"))
hits = defaultdict(list)
cols = "query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,qcov,tcov,qlen,tlen".split(",")
with open(H) as f:
    for ln in f:
        c = ln.rstrip("\n").split("\t")
        if len(c) < len(cols):
            continue
        r = dict(zip(cols, c))
        hits[r["query"]].append(r)


def base(t):
    t = t.split()[0] if t else t
    return re.sub(r"-model_v\d+(\.\w+)?$", "", re.sub(r"\.(cif|pdb)(\.gz)?$", "", t))


def ok(r):
    return float(r["fident"]) > 0.60 and float(r["qcov"]) > 0.80


rows = []
for s in sample:
    q, sub, arch = s["query"], s["subset"], s["archived_top1_target"]
    hs = hits.get(q, [])
    top = hs[0] if hs else None
    passing = [h for h in hs if ok(h)]
    a_hit = bool(top and ok(top)); b_hit = bool(passing)
    a_t = top["target"] if a_hit else "-"
    b_t = passing[0]["target"] if b_hit else "-"
    arch_b = base(arch) if arch != "-" else "-"
    rank = next((i + 1 for i, h in enumerate(hs) if base(h["target"]) == arch_b), 0) if arch != "-" else 0
    rows.append({"query": q, "subset": sub, "length_aa": s["length_aa"], "archived_hit": int(arch != "-"),
                 "archived_target": arch, "n_hits": len(hs), "n_hits_passing": len(passing),
                 "A_hit": int(a_hit), "A_target": a_t, "B_hit": int(b_hit), "B_target": b_t,
                 "B_fident": passing[0]["fident"] if b_hit else "", "B_qcov": passing[0]["qcov"] if b_hit else "",
                 "same_target_A": int(arch != "-" and a_hit and base(a_t) == arch_b),
                 "same_target_B": int(arch != "-" and b_hit and base(b_t) == arch_b),
                 "same_target_verbatim_B": int(arch != "-" and b_hit and b_t.split()[0] == arch),
                 "archived_target_rank_any": rank,
                 "archived_target_passes": int(any(base(h["target"]) == arch_b and ok(h) for h in hs)) if arch != "-" else 0})
with open(os.path.join(O, "per_query.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
summ = defaultdict(lambda: defaultdict(int))
for r in rows:
    d = summ[r["subset"]]
    d["n"] += 1
    for k in ("archived_hit", "A_hit", "B_hit", "same_target_A", "same_target_B", "same_target_verbatim_B", "archived_target_passes"):
        d[k] += r[k]
    d["any_hit"] += int(r["n_hits"] > 0)
    d["archived_target_in_hit_list"] += int(r["archived_target_rank_any"] > 0)
    d["status_agree_B"] += int(r["archived_hit"] == r["B_hit"])
    d["status_agree_A"] += int(r["archived_hit"] == r["A_hit"])
keys = ["n", "archived_hit", "any_hit", "A_hit", "B_hit", "status_agree_A", "status_agree_B", "same_target_A",
        "same_target_B", "same_target_verbatim_B", "archived_target_in_hit_list", "archived_target_passes"]
with open(os.path.join(O, "summary.tsv"), "w") as f:
    f.write("subset\t" + "\t".join(keys) + "\n")
    for sub in sorted(summ):
        f.write(sub + "\t" + "\t".join(str(summ[sub][k]) for k in keys) + "\n")
print(open(os.path.join(O, "summary.tsv")).read())
