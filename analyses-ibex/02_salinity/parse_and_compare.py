#!/usr/bin/env python3
"""Apply kofam per-KO thresholds to hmmsearch domtbl, build KO copy-number
matrix per MAG, then compare osmoadaptation repertoire 70 vs 150 g/L."""
import os, glob, csv, sys
from collections import defaultdict

import os
for _v in ('EQ_METAGENOMICS_SCRATCH', 'EQ_WORK_DIR', 'IBEX_SCRATCH'):
    if _v not in os.environ:
        raise SystemExit(f"set environment variable {_v} (see analyses-ibex/env.example.sh)")
BASE = os.path.expandvars("${EQ_WORK_DIR}/02_salinity")
HMMDIR = f"{BASE}/hmmsearch"
KOLIST = os.path.expandvars("${EQ_METAGENOMICS_SCRATCH}/databases/dram/kofam_ko_list.tsv")
OSMO = f"{BASE}/osmo_kos.tsv"

# genome sizes (bp) computed from MAG_assembly_fasta lengths, filled below
NUCDIR = os.path.expandvars("${IBEX_SCRATCH}/EmptyQuarter_Data/cultures/assemblies/assemblies_tiannyu_2025/EQ_MAG_TN_updated/MAG_assembly_fasta")

# ---- load kofam thresholds ----
thr = {}        # KO -> (threshold, score_type)
ko_def = {}
with open(KOLIST) as fh:
    r = csv.reader(fh, delimiter="\t")
    header = next(r)
    for row in r:
        if len(row) < 4: continue
        ko, t, stype, ptype = row[0], row[1], row[2], row[3]
        ko_def[ko] = row[-1] if len(row) > 11 else ""
        if t in ("-", "", None):
            thr[ko] = (None, stype)   # no threshold -> skip (kofam marks as '-')
        else:
            try: thr[ko] = (float(t), stype)
            except ValueError: thr[ko] = (None, stype)

# ---- genome sizes ----
def fasta_len(path):
    n = 0
    with open(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                n += len(line.strip())
    return n

gsize = {}
for fa in glob.glob(f"{NUCDIR}/*59-SR1*.fasta"):
    gsize[os.path.basename(fa)[:-6]] = fasta_len(fa)

# ---- parse each MAG domtbl, apply thresholds ----
# domtblout columns: target_name(0) ... query_name(3)=KO, full_seq_score(7),
#                    best_dom_score(13)
def parse_domtbl(path):
    """Return dict KO -> set of protein targets passing threshold (copy number)."""
    best = defaultdict(dict)  # KO -> {protein: best score for chosen score_type}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"): continue
            p = line.split()
            if len(p) < 14: continue
            target = p[0]; ko = p[3]
            full_score = float(p[7]); dom_score = float(p[13])
            if ko not in thr: continue
            t, stype = thr[ko]
            if t is None: continue
            score = full_score if stype == "full" else dom_score
            if score >= t:
                cur = best[ko].get(target, 0.0)
                if score > cur:
                    best[ko][target] = score
    return {ko: len(d) for ko, d in best.items()}  # copy number per KO

mag_ko = {}   # mag -> {KO: copynumber}
for dt in sorted(glob.glob(f"{HMMDIR}/*.domtbl")):
    mag = os.path.basename(dt)[:-7]
    mag_ko[mag] = parse_domtbl(dt)

mags = sorted(mag_ko)
def salinity(m): return "150" if "-150" in m else "70"
mags70 = [m for m in mags if salinity(m) == "70"]
mags150 = [m for m in mags if salinity(m) == "150"]

# ---- write full KO matrix ----
all_ko = sorted({k for m in mags for k in mag_ko[m]})
with open(f"{BASE}/ko_matrix.tsv", "w") as o:
    o.write("KO\tsalinity\t" + "\t".join(mags) + "\tdefinition\n")
    pass
with open(f"{BASE}/ko_copynumber.tsv", "w") as o:
    o.write("KO\t" + "\t".join(mags) + "\tdefinition\n")
    for ko in all_ko:
        row = [str(mag_ko[m].get(ko, 0)) for m in mags]
        o.write(f"{ko}\t" + "\t".join(row) + f"\t{ko_def.get(ko,'')}\n")

# ---- osmoadaptation focused comparison ----
osmo = []  # (KO, category, gene, desc)
with open(OSMO) as fh:
    r = csv.reader(fh, delimiter="\t"); next(r)
    for row in r:
        if len(row) >= 4: osmo.append(tuple(row[:4]))

# per-MAG genome size in Mbp
gmbp = {m: gsize.get(m, 0)/1e6 for m in mags}

def group_stats(ko_subset, mag_list):
    """sum copies across KOs in subset for each mag, return per-genome mean and per-Mbp mean."""
    per_genome = []
    per_mbp = []
    for m in mag_list:
        tot = sum(mag_ko[m].get(ko, 0) for ko in ko_subset)
        per_genome.append(tot)
        if gmbp[m] > 0:
            per_mbp.append(tot / gmbp[m])
    pg = sum(per_genome)/len(per_genome) if per_genome else 0
    pm = sum(per_mbp)/len(per_mbp) if per_mbp else 0
    return pg, pm

# per-KO table
with open(f"{BASE}/osmo_per_ko.tsv", "w") as o:
    o.write("KO\tcategory\tgene\tdescription\t"
            "n70_with\tn150_with\tmean_copies_70\tmean_copies_150\t"
            "copies_per_Mbp_70\tcopies_per_Mbp_150\n")
    for ko, cat, gene, desc in osmo:
        n70 = sum(1 for m in mags70 if mag_ko[m].get(ko,0) > 0)
        n150 = sum(1 for m in mags150 if mag_ko[m].get(ko,0) > 0)
        mc70 = sum(mag_ko[m].get(ko,0) for m in mags70)/len(mags70)
        mc150 = sum(mag_ko[m].get(ko,0) for m in mags150)/len(mags150)
        pm70 = (sum(mag_ko[m].get(ko,0)/gmbp[m] for m in mags70 if gmbp[m]>0)/len(mags70))
        pm150 = (sum(mag_ko[m].get(ko,0)/gmbp[m] for m in mags150 if gmbp[m]>0)/len(mags150))
        o.write(f"{ko}\t{cat}\t{gene}\t{desc}\t{n70}\t{n150}\t"
                f"{mc70:.3f}\t{mc150:.3f}\t{pm70:.4f}\t{pm150:.4f}\n")

# per-category summary
cats = {}
for ko, cat, gene, desc in osmo:
    cats.setdefault(cat, []).append(ko)
with open(f"{BASE}/osmo_per_category.tsv", "w") as o:
    o.write("category\tmean_copies_per_genome_70\tmean_copies_per_genome_150\t"
            "mean_copies_per_Mbp_70\tmean_copies_per_Mbp_150\n")
    for cat in sorted(cats):
        pg70, pm70 = group_stats(cats[cat], mags70)
        pg150, pm150 = group_stats(cats[cat], mags150)
        o.write(f"{cat}\t{pg70:.3f}\t{pg150:.3f}\t{pm70:.4f}\t{pm150:.4f}\n")

# overall
allk = [ko for ko,_,_,_ in osmo]
pg70,pm70 = group_stats(allk, mags70)
pg150,pm150 = group_stats(allk, mags150)

# ---- per-MAG summary ----
with open(f"{BASE}/mag_summary.tsv", "w") as o:
    o.write("mag\tsalinity\tgenome_Mbp\tn_proteins_with_KO_hit\ttotal_KOs\tosmo_total_copies\tosmo_copies_per_Mbp\n")
    for m in mags:
        nko = len(mag_ko[m])
        nkos = sum(mag_ko[m].values())
        osmo_tot = sum(mag_ko[m].get(ko,0) for ko in allk)
        opm = osmo_tot/gmbp[m] if gmbp[m]>0 else 0
        o.write(f"{m}\t{salinity(m)}\t{gmbp[m]:.2f}\t{nko}\t{nkos}\t{osmo_tot}\t{opm:.3f}\n")

print("=== osmoadaptation overall ===")
print(f"70 g/L  (n={len(mags70)}): {pg70:.2f} copies/genome, {pm70:.3f} copies/Mbp")
print(f"150 g/L (n={len(mags150)}): {pg150:.2f} copies/genome, {pm150:.3f} copies/Mbp")
print("Wrote: ko_copynumber.tsv osmo_per_ko.tsv osmo_per_category.tsv mag_summary.tsv")
