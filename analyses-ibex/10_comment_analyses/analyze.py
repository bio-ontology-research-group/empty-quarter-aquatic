#!/usr/bin/env python3
import sys, csv, statistics
from collections import defaultdict

import os
for _v in ('EQ_WORK_DIR',):
    if _v not in os.environ:
        raise SystemExit(f"set environment variable {_v} (see analyses-ibex/env.example.sh)")
W=os.path.expandvars("${EQ_WORK_DIR}/10_comment_analyses")
CW=os.path.expandvars("${EQ_WORK_DIR}/00_crosswalk/crosswalk.tsv")

# ---- load crosswalk
genomes=[]  # list of dict
cw={}
with open(CW) as f:
    r=csv.DictReader(f, delimiter="\t")
    for row in r:
        genomes.append(row); cw[row["catalog_key"]]=row
keys=[g["catalog_key"] for g in genomes]
site={g["catalog_key"]:g["site"] for g in genomes}
src={g["catalog_key"]:g["source"] for g in genomes}
cls={g["catalog_key"]:g["class"] for g in genomes}
taxon={g["catalog_key"]:g["gtdb_taxon"] for g in genomes}

# ---- load KO thresholds
thr={}; stype={}
with open(f"{W}/ko_thresh.tsv") as f:
    r=csv.DictReader(f, delimiter="\t")
    for row in r:
        thr[row["knum"]]=float(row["threshold"]); stype[row["knum"]]=row["score_type"]

KONAME={}
with open(f"{W}/target_kos.txt") as f:
    for ln in f:
        p=ln.rstrip("\n").split("\t"); KONAME[p[0]]=p[2]

# ---- load hmm hits, apply adaptive threshold
# all_hits: catalog_key target query full_score best_dom_score
present=defaultdict(set)  # ck -> set(KO)
with open(f"{W}/all_hits.tsv") as f:
    r=csv.DictReader(f, delimiter="\t")
    for row in r:
        ck=row["catalog_key"]; ko=row["query"]
        if ko not in thr: continue
        fs=float(row["full_score"]); ds=float(row["best_dom_score"])
        score = fs if stype[ko]=="full" else ds
        if score >= thr[ko]:
            present[ck].add(ko)

def has(ck,ko): return ko in present.get(ck,set())

# convenience: site subsets
S59=[k for k in keys if site[k]=="S59"]
S60=[k for k in keys if site[k]=="S60"]

def wilcox(a,b):
    # Mann-Whitney U two-sided normal approx
    na,nb=len(a),len(b)
    if na==0 or nb==0: return (None,None)
    comb=sorted([(v,0) for v in a]+[(v,1) for v in b])
    # rank with ties
    ranks=[0.0]*len(comb); i=0
    while i<len(comb):
        j=i
        while j+1<len(comb) and comb[j+1][0]==comb[i][0]: j+=1
        avg=(i+1+j+1)/2.0
        for t in range(i,j+1): ranks[t]=avg
        i=j+1
    Ra=sum(ranks[idx] for idx,(v,g) in enumerate(comb) if g==0)
    Ua=Ra - na*(na+1)/2.0
    Ub=na*nb-Ua
    U=min(Ua,Ub)
    mu=na*nb/2.0
    # tie correction
    from collections import Counter
    allv=[v for v,_ in comb]; cnt=Counter(allv); n=len(allv)
    tie=sum(t**3-t for t in cnt.values())
    sd=( (na*nb/12.0)*((n+1)-tie/(n*(n-1))) )**0.5 if n>1 else 0
    if sd==0: return (U,None)
    z=(U-mu)/sd
    import math
    p=2*(1-0.5*(1+math.erf(abs(z)/math.sqrt(2))))
    return (U,p)

def med(x): return statistics.median(x) if x else float('nan')

out=[]

# ============ A. Photosystem ============
oxy=["K02703","K02704","K02705","K02706","K02689","K02690"]
anoxy=["K08928","K08929"]
with open(f"{W}/A_photosystem.tsv","w") as f:
    f.write("catalog_key\tsite\tclass\tgtdb_taxon\t"+ "\t".join(KONAME[k] for k in oxy+anoxy)+"\tany_oxygenic\tany_anoxygenic\n")
    nox=nan=ncyano=0
    for k in keys:
        vals=[("1" if has(k,ko) else "0") for ko in oxy+anoxy]
        ao=any(has(k,ko) for ko in oxy); aa=any(has(k,ko) for ko in anoxy)
        if ao: nox+=1
        if aa: nan+=1
        if "Cyanobacter" in taxon[k] or "Cyanobacter" in cls[k]: ncyano+=1
        f.write(f"{k}\t{site[k]}\t{cls[k]}\t{taxon[k]}\t"+"\t".join(vals)+f"\t{int(ao)}\t{int(aa)}\n")
out.append(("A", f"oxygenic_PS_genomes={nox}/211; anoxygenic_RC_genomes={nan}/211; cyanobacteria_genomes={ncyano}/211"))

# ============ B. CBB diagnostic ============
with open(f"{W}/B_cbb.tsv","w") as f:
    f.write("catalog_key\tsite\tclass\tgtdb_taxon\thas_rbcL_K01601\thas_rbcS_K01602\thas_prkB_K00855\thas_both_rbcL_prkB\tcbb_competent_crosswalk\trubisco_inmodel_crosswalk\n")
    nrbcl=nprk=nboth=0; both_set=set()
    for k in keys:
        rl=has(k,"K01601"); rs=has(k,"K01602"); pk=has(k,"K00855")
        both=rl and pk
        if rl: nrbcl+=1
        if pk: nprk+=1
        if both: nboth+=1; both_set.add(k)
        f.write(f"{k}\t{site[k]}\t{cls[k]}\t{taxon[k]}\t{int(rl)}\t{int(rs)}\t{int(pk)}\t{int(both)}\t{cw[k]['cbb_competent']}\t{cw[k]['rubisco_inmodel']}\n")
    cbb_cw=set(k for k in keys if cw[k]['cbb_competent'] in ('1','yes','True','true'))
    overlap=both_set & cbb_cw
out.append(("B", f"has_rbcL={nrbcl}; has_prkB={nprk}; has_BOTH_rbcL+prkB={nboth}; crosswalk_cbb_competent={len(cbb_cw)}; overlap(both & cbb_competent)={len(overlap)}; both_set={sorted(both_set)}; cbb_cw={sorted(cbb_cw)}"))

# ============ D. K+ uptake / salt-out ============
kup=["K03499","K03498","K05808","K09696","K09697","K01546","K01547","K01548","K03549"]
saltout=["K06718","K00836","K06720","K00108","K00130"]
ect=["K06718","K00836","K06720"]; bet=["K00108","K00130"]
with open(f"{W}/D_potassium_saltout.tsv","w") as f:
    f.write("catalog_key\tsite\tclass\tany_Kuptake\tany_ectoine\tany_betaine\tany_saltout\tboth_Kuptake_and_saltout\t"+ "\t".join(KONAME[k] for k in kup+saltout)+"\n")
    for k in keys:
        ak=any(has(k,ko) for ko in kup)
        ae=any(has(k,ko) for ko in ect)
        ab=any(has(k,ko) for ko in bet)
        aso=ae or ab
        both=ak and aso
        vals=[("1" if has(k,ko) else "0") for ko in kup+saltout]
        f.write(f"{k}\t{site[k]}\t{cls[k]}\t{int(ak)}\t{int(ae)}\t{int(ab)}\t{int(aso)}\t{int(both)}\t"+"\t".join(vals)+"\n")
    def frac(subset, fn):
        n=len(subset); c=sum(1 for k in subset if fn(k)); return c,n,(c/n if n else 0)
    s59k=frac(S59, lambda k: any(has(k,ko) for ko in kup))
    s59so=frac(S59, lambda k: any(has(k,ko) for ko in saltout))
    s59both=frac(S59, lambda k: any(has(k,ko) for ko in kup) and any(has(k,ko) for ko in saltout))
out.append(("D", f"S59 K+uptake {s59k[0]}/{s59k[1]} ({s59k[2]:.3f}); S59 ectoine/betaine {s59so[0]}/{s59so[1]} ({s59so[2]:.3f}); S59 BOTH {s59both[0]}/{s59both[1]} ({s59both[2]:.3f})"))

# ============ E. Sulfur load ============
sko=["K11180","K11181","K17222","K17224","K17225","K17223","K17226","K17227","K00394","K00395","K00958","K03119","K00299","K17218","K17229","K08352"]
def sload(k): return sum(1 for ko in sko if has(k,ko))
with open(f"{W}/E_sulfur_load.tsv","w") as f:
    f.write("catalog_key\tsite\tclass\tS_gene_load\t"+ "\t".join(KONAME[k] for k in sko)+"\n")
    for k in keys:
        vals=[("1" if has(k,ko) else "0") for ko in sko]
        f.write(f"{k}\t{site[k]}\t{cls[k]}\t{sload(k)}\t"+"\t".join(vals)+"\n")
l59=[sload(k) for k in S59]; l60=[sload(k) for k in S60]
U,p=wilcox(l59,l60)
# within Bacilli and Gammaproteobacteria
def within(clname):
    a=[sload(k) for k in S59 if cls[k]==clname]; b=[sload(k) for k in S60 if cls[k]==clname]
    UU,pp=wilcox(a,b)
    return (len(a),med(a),statistics.mean(a) if a else float('nan'),len(b),med(b),statistics.mean(b) if b else float('nan'),pp)
bac=within("Bacilli"); gam=within("Gammaproteobacteria")
out.append(("E", f"S59 n={len(l59)} mean={statistics.mean(l59):.3f} med={med(l59)}; S60 n={len(l60)} mean={statistics.mean(l60):.3f} med={med(l60)}; MWU_p={p}; "
    f"Bacilli S59(n={bac[0]},mean={bac[2]:.2f},med={bac[1]}) vs S60(n={bac[3]},mean={bac[5]:.2f},med={bac[4]}) p={bac[6]}; "
    f"Gammaproteo S59(n={gam[0]},mean={gam[2]:.2f},med={gam[1]}) vs S60(n={gam[3]},mean={gam[5]:.2f},med={gam[4]}) p={gam[6]}"))

# ============ C. Culturability (seqstats) ============
Cres=""
import os
if os.path.exists(f"{W}/seqstats.tsv"):
    rows=[]
    with open(f"{W}/seqstats.tsv") as f:
        r=csv.DictReader(f, delimiter="\t")
        for row in r: rows.append(row)
    def fnum(x):
        try: return float(x)
        except: return None
    wgs=[r for r in rows if r["source"]=="WGS"]; mag=[r for r in rows if r["source"]=="MAG"]
    def col(rs,c,div=1.0): return [fnum(r[c])/div for r in rs if fnum(r[c]) is not None]
    gc_w=col(wgs,"GC"); gc_m=col(mag,"GC")
    len_w=col(wgs,"sum_len",1e6); len_m=col(mag,"sum_len",1e6)
    ct_w=col(wgs,"num_seqs"); ct_m=col(mag,"num_seqs")
    Uc,pc=wilcox(gc_w,gc_m)
    gc59=col([r for r in rows if r["site"]=="S59"],"GC"); gc60=col([r for r in rows if r["site"]=="S60"],"GC")
    Cres=(f"WGS n={len(wgs)} medGC={med(gc_w):.2f} medLenMb={med(len_w):.3f} medContigs={med(ct_w)}; "
          f"MAG n={len(mag)} medGC={med(gc_m):.2f} medLenMb={med(len_m):.3f} medContigs={med(ct_m)}; "
          f"GC MWU WGSvsMAG p={pc}; medGC S59={med(gc59):.2f} S60={med(gc60):.2f}")
    out.append(("C", Cres))
else:
    out.append(("C","seqstats.tsv not yet present"))

# ---- write SUMMARY data dump
with open(f"{W}/SUMMARY_DATA.txt","w") as f:
    for tag,line in out:
        f.write(f"{tag}: {line}\n")
        print(f"{tag}: {line}")
