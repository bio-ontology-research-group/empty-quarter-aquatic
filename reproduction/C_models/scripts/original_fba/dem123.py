import os as _os  # reproduction patch: paths from environment (SCAV_RUN, EQ_GENOME_META); analysis logic unchanged
import cobra, glob, sys, statistics
from cobra.flux_analysis import loopless_solution
cobra.Configuration().solver="glpk"
RUN=_os.environ.get("SCAV_RUN") or _os.sys.exit("set SCAV_RUN, see reproduction/env.example.sh"); MODELS=f"{RUN}/gapsmith_models"  # reproduction patch: was a hard-coded cluster path
META=_os.environ.get("EQ_GENOME_META") or _os.sys.exit("set EQ_GENOME_META, see reproduction/env.example.sh")  # reproduction patch: was a hard-coded cluster path
LIMIT=set(sys.argv[1:])

def clsmap():
    m={}
    for ln in open(META,encoding="utf-8",errors="replace"):
        c=ln.rstrip("\n").split("\t")
        if len(c)<9 or c[0]=="GenomeID": continue
        cl="NA"
        for t in c[8].split(";"):
            if t.startswith("c__"): cl=t[3:] or "NA"
        m[c[2]]={"cls":cl,"gid":c[0]}
    return m
CM=clsmap()
man={}
for ln in open(f"{RUN}/metadata/manifest.tsv"):
    c=ln.rstrip("\n").split("\t")
    if len(c)>=6: man[c[0]]={"site":c[3],"tax":c[5]}

def ec2seed(rt):
    d={}
    with open(rt,encoding="utf-8",errors="replace") as f:
        h=f.readline().rstrip("\n").split("\t"); idx={n:i for i,n in enumerate(h)}
        ei,di,pi=idx.get("ec"),idx.get("dbhit"),idx.get("pathway")
        for ln in f:
            c=ln.rstrip("\n").split("\t")
            if ei is None or di is None or di>=len(c): continue
            seeds=[t for t in c[di].split() if t.startswith("rxn")]
            if not seeds: continue
            ec=c[ei].strip(); pw=c[pi].strip().strip("|") if (pi is not None and pi<len(c)) else ""
            for s in seeds:
                if ec: d.setdefault(ec,set()).add(s)
                if pw=="PWY-6642": d.setdefault("CYSTEATE_DEG",set()).add(s)
    return d

def rxns_for(m,seeds,ids):
    return [f"{s}_c0" for s in seeds if f"{s}_c0" in ids]

def loopless_flux(m,rid):
    try:
        m.objective=m.reactions.get_by_id(rid); m.objective_direction="max"
        v=m.slim_optimize(); v=v if v==v else 0
        if abs(v)<1e-9:
            m.objective_direction="min"; v=m.slim_optimize(); v=v if v==v else 0
            if abs(v)<1e-9: return 0.0
        ll=loopless_solution(m); return ll.fluxes.get(rid,0.0)
    except Exception: return 0.0

ALT={"2.3.3.8":"rTCA(ACL)","1.2.7.3":"rTCA(OGOR)","1.2.7.4":"WL(CODH)","2.3.1.169":"WL(ACS)","1.2.1.75":"3HP(MCR)","4.2.1.120":"4HB"}
HYD=["1.12.7.2","1.12.99.6","1.12.1.2","1.12.1.3","1.12.2.1"]
rows=[]
keys=sorted(LIMIT) if LIMIT else sorted(man)
for ok in keys:
    mp=glob.glob(f"{MODELS}/{ok}/*-filled.xml"); rt=glob.glob(f"{MODELS}/{ok}/*-all-Reactions.tbl")
    if not mp or not rt: continue
    try: m=cobra.io.read_sbml_model(mp[0])
    except Exception as e: sys.stderr.write(f"load {ok}: {e}\n"); continue
    ecs=ec2seed(rt[0]); site=man[ok]["site"]; cls=CM.get(ok,{}).get("cls","NA"); tax=man[ok]["tax"]
    maxbio=m.slim_optimize(); maxbio=maxbio if maxbio==maxbio else 0.0
    ids=set(r.id for r in m.reactions)
    rec={"ok":ok,"site":site,"cls":cls,"tax":tax,"maxbio":round(maxbio,4)}
    bio=[r for r in m.reactions if r.objective_coefficient!=0]
    with m:
        if maxbio>1e-6 and bio: bio[0].lower_bound=0.1*maxbio
        for ex in ("EX_cpd00011_e0","EX_cpd00528_e0","EX_cpd11640_e0"):
            if ex in ids and m.reactions.get_by_id(ex).lower_bound>-1e-6:
                m.reactions.get_by_id(ex).lower_bound=-10
        rub=rxns_for(m,ecs.get("4.1.1.39",set()),ids); prk=rxns_for(m,ecs.get("2.7.1.19",set()),ids)
        rec["rubisco_inmodel"]=int(bool(rub)); rec["prk_inmodel"]=int(bool(prk))
        cbb=max((abs(loopless_flux(m,r)) for r in rub),default=0.0) if (rub and maxbio>1e-6) else 0.0
        rec["cbb_flux_ll"]=round(cbb,3); rec["cbb_competent"]=int(bool(rub) and bool(prk) and cbb>1e-6)
        rec["alt_fix"]=";".join(sorted({ALT[e] for e in ALT if e in ecs and rxns_for(m,ecs[e],ids)})) or "-"
        nit=rxns_for(m,ecs.get("1.18.6.1",set()),ids); rec["nif_inmodel"]=int(bool(nit))
        nflux=max((abs(loopless_flux(m,r)) for r in nit),default=0.0) if (nit and maxbio>1e-6) else 0.0
        rec["nif_flux_ll"]=round(nflux,3); rec["nif_flux_capable"]=int(nflux>1e-6)
        hyd=[]; 
        for e in HYD: hyd+=rxns_for(m,ecs.get(e,set()),ids)
        hyd_coupled=0
        if nflux>1e-6 and hyd:
            with m:
                nr=m.reactions.get_by_id(nit[0])
                if nr.upper_bound>0: nr.lower_bound=min(0.5*nflux,nr.upper_bound)
                s=m.optimize()
                if s.status=="optimal": hyd_coupled=int(any(abs(s.fluxes.get(h,0))>1e-6 for h in hyd))
        rec["hyd_inmodel"]=int(bool(hyd)); rec["hyd_coupled"]=hyd_coupled
        cdeg=rxns_for(m,ecs.get("CYSTEATE_DEG",set()),ids)
        cf=max((abs(loopless_flux(m,r)) for r in cdeg),default=0.0) if (cdeg and maxbio>1e-6) else 0.0
        rec["cysteate_confirmed"]=int(cf>1e-6)
        sqr=rxns_for(m,ecs.get("1.8.5.4",set()),ids)+rxns_for(m,ecs.get("1.8.2.2",set()),ids)
        ox=0.0
        if sqr and maxbio>1e-6:
            with m:
                if "EX_cpd00239_e0" in ids: m.reactions.get_by_id("EX_cpd00239_e0").lower_bound=-10
                ox=max((abs(loopless_flux(m,r)) for r in sqr),default=0.0)
        rec["sox_inmodel"]=int(bool(sqr)); rec["ox_S_capable"]=int(ox>1e-6)
    rows.append(rec)

import csv
hdr=["ok","site","cls","tax","maxbio","rubisco_inmodel","prk_inmodel","cbb_flux_ll","cbb_competent","alt_fix",
     "nif_inmodel","nif_flux_ll","nif_flux_capable","hyd_inmodel","hyd_coupled","cysteate_confirmed","sox_inmodel","ox_S_capable"]
out=f"{RUN}/results/dem123.tsv"
with open(out,"w",newline="") as fo:
    w=csv.DictWriter(fo,fieldnames=hdr,delimiter="\t",extrasaction="ignore"); w.writeheader()
    for r in rows: w.writerow(r)
def frac(site,key): 
    g=[r for r in rows if r["site"]==site]; return f"{sum(r.get(key,0) for r in g)}/{len(g)}"
print(f"analyzed {len(rows)} genomes")
print("=== DEM1 CBB ===")
for k in ("rubisco_inmodel","prk_inmodel","cbb_competent"): print(f"  {k:16} S59 {frac('S59',k)}  S60 {frac('S60',k)}")
print("  CBB-competent genomes:",[(r['ok'],r['tax'],r['site']) for r in rows if r['cbb_competent']][:25])
print("  alt C-fixation in-model:",sorted({r['alt_fix'] for r in rows if r['alt_fix']!='-'}))
print("=== DEM2 diazotrophy ===")
for k in ("nif_inmodel","nif_flux_capable","hyd_coupled"): print(f"  {k:16} S59 {frac('S59',k)}  S60 {frac('S60',k)}")
print("  nif flux-capable:",[(r['ok'],r['tax'],r['site']) for r in rows if r['nif_flux_capable']][:25])
print("=== DEM3 sulfur ===")
for k in ("cysteate_confirmed","sox_inmodel","ox_S_capable"): print(f"  {k:16} S59 {frac('S59',k)}  S60 {frac('S60',k)}")
print(f"wrote {out}")
