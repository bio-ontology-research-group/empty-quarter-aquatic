#!/usr/bin/env python3
# Build per-genome binary trait table for the phylo trait-environment test.
import csv
from collections import defaultdict

import os
for _v in ('EQ_METAGENOMICS_SCRATCH', 'EQ_WORK_DIR'):
    if _v not in os.environ:
        raise SystemExit(f"set environment variable {_v} (see analyses-ibex/env.example.sh)")
W   = os.path.expandvars("${EQ_WORK_DIR}/12_phylo_trait")
CA  = os.path.expandvars("${EQ_WORK_DIR}/10_comment_analyses")
CW  = os.path.expandvars("${EQ_WORK_DIR}/00_crosswalk/crosswalk.tsv")
SCAV= os.path.expandvars("${EQ_METAGENOMICS_SCRATCH}/06_aquatic_scavenging/results/fba_scav2.tsv")

# ---- crosswalk: site/class/source + model-derived booleans
rows=[]; cw={}
with open(CW) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        rows.append(r); cw[r["catalog_key"]]=r
keys=[r["catalog_key"] for r in rows]

# ---- KO thresholds (existing + new)
thr={}; stype={}
for tf in (f"{CA}/ko_thresh.tsv", f"{W}/hmm/new_ko_thresh.tsv"):
    with open(tf) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            thr[r["knum"]]=float(r["threshold"]); stype[r["knum"]]=r["score_type"]

# ---- presence of KO per genome, adaptive threshold (full vs domain score)
present=defaultdict(set)
def load_hits(path):
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            ck=r["catalog_key"]; ko=r["query"]
            if ko not in thr: continue
            fs=float(r["full_score"]); ds=float(r["best_dom_score"])
            score = fs if stype[ko]=="full" else ds
            if score>=thr[ko]: present[ck].add(ko)
load_hits(f"{CA}/all_hits.tsv")
load_hits(f"{W}/new_hits.tsv")
def H(ck,*kos): return 1 if any(k in present.get(ck,set()) for k in kos) else 0

# ---- cysteate from fba_scav2 (flux_triggered, keyed by outkey=catalog_key)
cyste={}
with open(SCAV) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["category"]=="cysteate":
            cyste[r["outkey"]]=int(r["flux_triggered"])

def B(r,col): return 1 if str(r.get(col,"0")).strip() in ("1","yes","True","true") else 0

# ---- trait panel
TRAITS=["umuC_tls","ectoine","kdp_potassium","cysteate","taurine_dox","dsrAB",
        "sox_thiosulf","nif_nitrogenase","rubisco_cbb","hyd_nife","t4ss_conj","nir_denit"]

out=[]
for r in rows:
    ck=r["catalog_key"]
    t={
      "umuC_tls":       H(ck,"K03502"),                # DNA pol V umuC (translesion synthesis)
      "ectoine":        H(ck,"K06720"),                # ectoine synthase ectC
      "kdp_potassium":  H(ck,"K01547"),                # kdpB salt-induced K+ pump
      "cysteate":       cyste.get(ck, 0),              # cysteate degradation (FBA flux)
      "taurine_dox":    H(ck,"K03119"),                # taurine dioxygenase (organosulfur)
      "dsrAB":          H(ck,"K11180","K11181"),       # dissim. sulfite reductase
      "sox_thiosulf":   B(r,"sox_inmodel"),            # Sox thiosulfate oxidation
      "nif_nitrogenase":B(r,"nif_flux_capable"),       # nitrogenase (flux-capable)
      "rubisco_cbb":    B(r,"cbb_competent"),          # RuBisCO / CBB carbon fixation
      "hyd_nife":       B(r,"hyd_inmodel"),            # [NiFe]-hydrogenase
      "t4ss_conj":      H(ck,"K03199","K03205"),       # conjugation/T4SS virB4|virD4
      "nir_denit":      H(ck,"K00368","K15864"),       # denitrification nirK|nirS
    }
    out.append((ck,r["site"],r["class"],r["source"],r["microhabitat"],t))

with open(f"{W}/trait_table.tsv","w") as f:
    f.write("catalog_key\tsite\tclass\tsource\tmicrohabitat\t"+"\t".join(TRAITS)+"\n")
    for ck,site,cls,src,mh,t in out:
        f.write(ck+"\t"+site+"\t"+cls+"\t"+src+"\t"+mh+"\t"+"\t".join(str(t[x]) for x in TRAITS)+"\n")

# ---- prevalence summary to stdout
print("trait\tS59_n\tS59_prev\tS60_n\tS60_prev\toverall_n")
for tr in TRAITS:
    n59=p59=n60=p60=0
    for ck,site,cls,src,mh,t in out:
        if site=="S59": n59+=1; p59+=t[tr]
        else: n60+=1; p60+=t[tr]
    print(f"{tr}\t{p59}/{n59}\t{p59/n59:.3f}\t{p60}/{n60}\t{p60/n60:.3f}\t{p59+p60}")
print(f"written {W}/trait_table.tsv  ({len(out)} genomes)")
