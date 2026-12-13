#!/usr/bin/env python3
"""Part G check: archived auxiliary candidate-family tables (excluded from the revised manuscript
supplement) follow from the clustering, gene and gap tables. Exit 0 when all hold."""
import csv, subprocess, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; RES = HERE / "results"
bad = []; files = ["npf_clusters.tsv", "recurring_families.tsv", "member_links.tsv", "summary.tsv"]
before = {f: (RES / f).read_text() for f in files}
subprocess.run([sys.executable, str(HERE / "scripts/30_context.py")], check=True, capture_output=True)
bad += [f"{f} is not what 30_context.py writes" for f in files if (RES / f).read_text() != before[f]]
S = {r["quantity"]: r["value"] for r in csv.DictReader(open(RES / "summary.tsv"), delimiter="\t")}
R = list(csv.DictReader(open(RES / "recurring_families.tsv"), delimiter="\t")); top = R[0]
if not (top["s60_genomes"] == "0" and top["members_linked"] == top["n_members"] and top["linked_theme"] == "sulfur"): bad.append("top family changed")
print("\n".join(bad) if bad else f"part G (archived auxiliary analysis): {S['clusters with isolate proteins']} clusters, {len(R)} recurring families verified")
sys.exit(1 if bad else 0)
