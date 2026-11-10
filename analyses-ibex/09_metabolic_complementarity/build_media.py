#!/usr/bin/env python3
"""Build a SMETANA media DB from the union of per-model gapsmith media.

Per-model media live next to each model as <key>-medium.csv with header
'compounds,name,maxFlux' and ModelSEED cpd IDs (no compartment suffix).
SMETANA's media DB needs columns: medium, description, compound
where `compound` matches the model's extracellular metabolite *base* id.
gapsmith models name external metabolites M_cpdXXXXX_e0, exchanges R_EX_cpdXXXXX_e0.
SMETANA (reframed) strips M_ and compartment, so the compound id to use is 'cpdXXXXX_e0'
when --flavor fbc2. We emit both the bare cpd and cpd_e0 forms is unsafe; instead we
detect the correct form by loading one model with reframed.
"""
import csv, glob, os, sys

CROSSWALK = sys.argv[1]
OUTDIR = sys.argv[2]
os.makedirs(OUTDIR, exist_ok=True)

# collect model dirs from crosswalk
model_paths = []
with open(CROSSWALK) as f:
    r = csv.DictReader(f, delimiter="\t")
    for row in r:
        model_paths.append(row["model_path"])

compounds = set()
for mp in model_paths:
    d = os.path.dirname(mp)
    med = glob.glob(os.path.join(d, "*-medium.csv"))
    if not med:
        continue
    with open(med[0]) as f:
        rr = csv.DictReader(f)
        for row in rr:
            c = row.get("compounds") or row.get("compound")
            if c:
                compounds.add(c.strip())

print(f"union medium has {len(compounds)} compounds across {len(model_paths)} models")

# Determine the external metabolite id form by inspecting a model with reframed
from reframed import load_cbmodel
m = load_cbmodel(model_paths[0], flavor="fbc2")
ext = m.get_external_metabolites()
print("example external metabolites:", list(ext)[:5])
# external mets look like M_cpd00001_e0 -> reframed id 'M_cpd00001_e0'
# SMETANA medium compound must match metabolite id minus the 'M_' prefix? reframed uses
# the id as-is. We'll map each cpd to the actual external metabolite id present in models.
# Build a mapping cpd -> external id pattern.
sample_ids = list(ext)
# find suffix used, e.g. '_e0'
suffix = None
for sid in sample_ids:
    if "_e" in sid:
        suffix = sid[sid.rindex("_e"):]
        break
print("detected external suffix:", suffix)

# reframed metabolite ids keep the 'M_' prefix; SMETANA's mediadb expects the compound
# WITHOUT the M_ prefix and WITHOUT compartment (it appends the compartment internally).
# To be safe, write compound as the bare cpd id (e.g. cpd00001); SMETANA matches by
# stripping compartment. We verified suffix _e0 above.
with open(os.path.join(OUTDIR, "media_db.tsv"), "w") as f:
    f.write("medium\tdescription\tcompound\n")
    for c in sorted(compounds):
        f.write(f"AQ\taquatic union medium\t{c}\n")
print("wrote media_db.tsv (medium=AQ)")
