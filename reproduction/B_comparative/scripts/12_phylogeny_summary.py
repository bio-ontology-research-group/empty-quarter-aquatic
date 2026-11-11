#!/usr/bin/env python3
"""Collect the phylogeny checks into results/phylogeny/phylogeny_summary.json (keeps original_model
written by 90_original_methods.py). Usage: 12_phylogeny_summary.py RESULTS_DIR [PKG_ROOT]"""
import csv, hashlib, json, sys
from pathlib import Path
R = Path(sys.argv[1]) / "phylogeny"; PKG = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).resolve().parents[3]
f = R / "phylogeny_summary.json"; d = json.loads(f.read_text()) if f.exists() else {}
md5 = dict(reversed(l.split()) for l in open(R / "md5.txt"))
shipped_msa_md5 = "138e1c7cb48b92205bc80401ef532276"   # md5 of 12_phylo_trait/aquatic_bac120.msa.fasta on IBEX (not shipped in the package)
msa = next(v for k, v in md5.items() if k.endswith("rebuilt_bac120.msa.fasta"))
d["msa_identical_to_shipped"] = "yes" if msa == shipped_msa_md5 else "no"
d["msa_sequences"] = 211 if msa == shipped_msa_md5 else None
ship = hashlib.md5((PKG / "analyses-ibex/12_phylo_trait/aquatic_bac120.tree").read_bytes()).hexdigest()
d["tree_files_byte_identical_to_shipped"] = {Path(k).name: v == ship for k, v in md5.items() if k.endswith(".tree")}
mono = list(csv.DictReader(open(R / "clade_monophyly.tsv"), delimiter="\t"))
d["monophyly_groups"] = len(mono)
d["monophyly_lost"] = {t: sum(1 for r in mono if r["shipped"] == "TRUE" and r[t] == "FALSE") for t in mono[0] if t not in ("group", "n", "shipped")}
f.write_text(json.dumps(d, indent=1) + "\n"); print(json.dumps(d, indent=1))
