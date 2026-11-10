#!/usr/bin/env python3
"""Run SMETANA per community from MANIFEST.tsv.
  global   -> smetana -g (MRO/MIP, scales to large groups)
  detailed -> smetana -d (per-metabolite cross-feeding scores)
Outputs per community under results/. Uses the union media DB (medium=AQ).
A model-level solver is selected via env (CPLEX/GUROBI module loaded in the slurm wrapper).
"""
import csv, os, subprocess, sys

ROOT = os.path.dirname(os.path.abspath(__file__))
COMM = os.path.join(ROOT, "communities")
MEDIADB = os.path.join(COMM, "media_db.tsv")
RESULTS = os.path.join(ROOT, "results")
SMETANA = os.environ.get("SMETANA_BIN", "smetana")
os.makedirs(RESULTS, exist_ok=True)

def run(cmd):
    print(">>>", " ".join(cmd), flush=True)
    p = subprocess.run(cmd, capture_output=True, text=True)
    print(p.stdout[-4000:])
    if p.returncode != 0:
        print("STDERR:", p.stderr[-4000:], flush=True)
    return p.returncode

with open(os.path.join(COMM, "MANIFEST.tsv")) as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

for row in rows:
    mode, name, n, listfile = row["mode"], row["community"], int(row["n_models"]), row["listfile"]
    listfile = os.path.join(ROOT, listfile) if not os.path.isabs(listfile) else listfile
    with open(listfile) as lf:
        models = [l.strip() for l in lf if l.strip()]
    if len(models) < 2:
        print(f"SKIP {name}: <2 models")
        continue
    prefix = os.path.join(RESULTS, name)
    # No fixed medium: SMETANA detects each species' minimal medium from the complete
    # environment. With these ModelSEED gap-filled models a forced minimal medium
    # yields n/a metrics, whereas complete-env mode gives MRO + detailed cross-feeding.
    base = [SMETANA, "--flavor", "fbc2",
            "-o", prefix, "--solver", os.environ.get("SMETANA_SOLVER", "scip")]
    if mode == "global":
        cmd = base + ["-g"] + models
    else:
        cmd = base + ["-d"] + models
    rc = run(cmd)
    print(f"=== {name} ({mode}, {len(models)} models) rc={rc} ===\n", flush=True)

print("ALL DONE")
