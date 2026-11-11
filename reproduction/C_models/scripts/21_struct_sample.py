#!/usr/bin/env python3
"""Draw the documented random sample of protein-family representatives for the structural re-run
and check the archived structural-annotation outputs against the package proteins.

usage: 21_struct_sample.py STRUCT_ORIG_DIR PROTEIN_DIR KEYS OUT_DIR [SEED]

STRUCT_ORIG_DIR: the archived analysis_result/ directory (tn_{iso,mag}_{any_unmapped,stru_only_mapped}_top1.fasta,
                 target_mapping_stats_top1_full.tsv, magtarget_mapping_stats_top1_full.tsv)
PROTEIN_DIR:     package data/proteins (<catalog_key>.faa.gz, Prodigal headers)
KEYS:            catalog keys (one per line)
Sample (seed 20261111 unless given), drawn without replacement with random.Random(seed).sample on
sorted ID lists:
  iso_stru_only   250 of the isolate structure-only FASTA (archived: AFDB50 hit, no Swiss-Prot hit)
  iso_unmapped    250 of the isolate unannotated FASTA (archived: neither hit)
  iso_both        250 of the isolate queries in the AFDB50 mapping table that are not structure-only
                  (archived: AFDB50 hit and Swiss-Prot hit), restricted to queries whose genome prefix is
                  a catalog key so that the sequence can be taken from the package proteins
  mag_stru_only   all 306 MAG structure-only representatives
  mag_unmapped    200 of the MAG unannotated FASTA
Outputs: sample.fasta, sample.tsv (query, subset, archived top-1 AFDB50 target or '-'), and
archive_checks.json (prefix sets, catalogue coverage, sequence identity with package proteins).
"""
import ast, csv, gzip, json, os, random, sys
from collections import defaultdict

SD, PD, KEYS, OUT = sys.argv[1:5]
SEED = int(sys.argv[5]) if len(sys.argv) > 5 else 20261111
os.makedirs(OUT, exist_ok=True)
keys = {k.strip() for k in open(KEYS) if k.strip()}


def fasta(p):
    seqs, cur, buf = {}, None, []
    with open(p) as f:
        for ln in f:
            ln = ln.rstrip("\n")
            if ln.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf)
                cur, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    if cur is not None:
        seqs[cur] = "".join(buf)
    return seqs


def mapping(p):
    q2t = {}
    with open(p) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            for q in ast.literal_eval(r["clusters"]):
                q2t[q] = r["target"]
    return q2t


S = {n: fasta(os.path.join(SD, f"tn_{n}_top1.fasta")) for n in
     ("iso_any_unmapped", "iso_stru_only_mapped", "mag_any_unmapped", "mag_stru_only_mapped")}
M = {"iso": mapping(os.path.join(SD, "target_mapping_stats_top1_full.tsv")),
     "mag": mapping(os.path.join(SD, "magtarget_mapping_stats_top1_full.tsv"))}

# package proteins, only for the prefixes needed
need = defaultdict(set)
for src in ("iso", "mag"):
    for q in list(M[src]) + list(S[f"{src}_any_unmapped"]) + list(S[f"{src}_stru_only_mapped"]):
        pre, gene = q.split("|", 1)
        if pre in keys:
            need[pre].add(gene)
pkg = {}
for pre in sorted(need):
    p = os.path.join(PD, f"{pre}.faa.gz")
    cur, buf = None, []
    with gzip.open(p, "rt") as f:
        for ln in f:
            ln = ln.rstrip("\n")
            if ln.startswith(">"):
                if cur is not None and cur in need[pre]:
                    pkg[f"{pre}|{cur}"] = "".join(buf)
                cur, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
        if cur is not None and cur in need[pre]:
            pkg[f"{pre}|{cur}"] = "".join(buf)

checks = {"seed": SEED}
for src in ("iso", "mag"):
    allq = set(M[src]) | set(S[f"{src}_any_unmapped"])
    pres = {q.split("|", 1)[0] for q in allq | set(S[f"{src}_stru_only_mapped"])}
    checks[src] = {
        "archived_queries_mapping_table": len(M[src]),
        "archived_targets_mapping_table": len(set(M[src].values())),
        "archived_unmapped": len(S[f"{src}_any_unmapped"]),
        "archived_structure_only": len(S[f"{src}_stru_only_mapped"]),
        "structure_only_not_in_mapping": len(set(S[f"{src}_stru_only_mapped"]) - set(M[src])),
        "unmapped_in_mapping": len(set(S[f"{src}_any_unmapped"]) & set(M[src])),
        "genome_prefixes": len(pres),
        "prefixes_not_catalogue_keys": sorted(pres - keys),
    }
    for sub in ("any_unmapped", "stru_only_mapped"):
        d = S[f"{src}_{sub}"]
        inpkg = [q for q in d if q in pkg]
        same = sum(pkg[q].rstrip("*") == d[q].rstrip("*") for q in inpkg)
        checks[src][f"{sub}_ids_found_in_package_proteins"] = len(inpkg)
        checks[src][f"{sub}_identical_sequence_in_package"] = same
        checks[src][f"{sub}_ids_with_catalogue_prefix_not_found"] = sum(
            1 for q in d if q.split("|", 1)[0] in keys and q not in pkg)
iso_pre = {q.split("|", 1)[0] for q in set(M["iso"]) | set(S["iso_any_unmapped"])}
mag_pre = {q.split("|", 1)[0] for q in set(M["mag"]) | set(S["mag_any_unmapped"])}
checks["catalogue_keys_absent_from_both_archives"] = sorted(keys - iso_pre - mag_pre)

rng = random.Random(SEED)
both_pool = sorted(q for q in M["iso"] if q not in S["iso_stru_only_mapped"] and q in pkg)
plan = [("iso_stru_only", sorted(S["iso_stru_only_mapped"]), 250, S["iso_stru_only_mapped"]),
        ("iso_unmapped", sorted(S["iso_any_unmapped"]), 250, S["iso_any_unmapped"]),
        ("iso_both", both_pool, 250, pkg),
        ("mag_stru_only", sorted(S["mag_stru_only_mapped"]), 306, S["mag_stru_only_mapped"]),
        ("mag_unmapped", sorted(S["mag_any_unmapped"]), 200, S["mag_any_unmapped"])]
checks["iso_both_pool_with_package_sequence"] = len(both_pool)
rows = []
with open(os.path.join(OUT, "sample.fasta"), "w") as fa:
    for name, pool, n, seqsrc in plan:
        pick = pool if n >= len(pool) else rng.sample(pool, n)
        for q in pick:
            src = name.split("_")[0]
            rows.append((q, name, M[src].get(q, "-"), len(seqsrc[q].rstrip("*"))))
            fa.write(f">{q}\n{seqsrc[q].rstrip('*')}\n")
with open(os.path.join(OUT, "sample.tsv"), "w") as f:
    f.write("query\tsubset\tarchived_top1_target\tlength_aa\n")
    for r in rows:
        f.write("\t".join(map(str, r)) + "\n")
checks["sample_size"] = len(rows)
json.dump(checks, open(os.path.join(OUT, "archive_checks.json"), "w"), indent=1)
print(json.dumps({k: v for k, v in checks.items() if k != "catalogue_keys_absent_from_both_archives"}, indent=1)[:4000])
