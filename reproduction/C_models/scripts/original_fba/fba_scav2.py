#!/usr/bin/env python3
import os as _os  # reproduction patch: paths from environment (SCAV_RUN, EQ_GENOME_META); analysis logic unchanged
# FBA organosulfur-scavenging test (biomass-constrained, triggered-flux, gene-supported).
# For each genome: keep the growth medium, require viability (biomass >= 10% of max),
# make every environmental organosulfur substrate available (intracellular sink uptake),
# then ask whether each GENE-SUPPORTED organosulfur-DEGRADATION reaction (good_blast, mapped
# from Reactions.tbl pathway membership) can carry nonzero flux. "Triggered" = max|flux|>1e-6.
import os, glob, csv, statistics, sys
import cobra
cobra.Configuration().solver="glpk"
RUN=_os.environ.get("SCAV_RUN") or _os.sys.exit("set SCAV_RUN, see reproduction/env.example.sh"); MODELS=f"{RUN}/gapsmith_models"  # reproduction patch: was a hard-coded cluster path
META=_os.environ.get("EQ_GENOME_META") or _os.sys.exit("set EQ_GENOME_META, see reproduction/env.example.sh")  # reproduction patch: was a hard-coded cluster path

PWY2CAT={
 "PWY-1263":"taurine","PWY-1264":"taurine","PWY0-981":"taurine","PWY-1541":"taurine","PWY-6321":"taurine","PWY-7387":"taurine",
 "PWY-1281":"sulfoacetaldehyde","PWY-5982":"sulfoacetaldehyde","PWY-6718":"sulfoacetaldehyde","PWY-6593":"sulfoacetate",
 "PWY-2601":"isethionate","PWY-6642":"cysteate",
 "PWY-6616":"sulfolactate","PWY-6637":"sulfolactate","PWY-6638":"sulfolactate","PWY-6641":"sulfolactate","PWY-6634":"sulfolactate",
 "PWY-6046":"DMSP","PWY-6049":"DMSP","PWY-6052":"DMSP","PWY-6056":"DMSP","PWY-6045":"DMSP","PWY-6048":"DMSP","PWY-6072":"DMSP",
 "PWY-6047":"DMS","PWY-6059":"DMS","PWY-6057":"DMS",
 "ALKANEMONOX-PWY":"sulfonate","DESULFONATION-PWY":"sulfonate","PWY-5165":"sulfonate","PWY-6043":"sulfonate","PWY-6044":"sulfonate",
 "P542-PWY":"choline-sulfate","PWY-7446":"sulfoquinovose","PWY-7722":"sulfoquinovose",
 "PWY-5259":"methanethiol","PWY-5260":"methanethiol",
}
ENV=["taurine","cysteate","isethionate","sulfolactate","dihydroxypropane","sulfopropanediol",
     "dimethylsulfoniopropionate","dimethyl sulfide","sulfoquinovose","choline-o-sulfate",
     "methanesulfonate","ethanesulfonate","propanesulfonate","benzenesulfonate","toluenesulfonate",
     "alkanesulfonate","homotaurine","hypotaurine","sulfoacetaldehyde","sulfoacetate"]

def load_meta():
    m={}
    with open(META,encoding="utf-8",errors="replace") as f:
        f.readline()
        for ln in f:
            c=ln.rstrip("\n").split("\t")
            if len(c)<9 or not c[0]: continue
            cls="NA"
            for t in c[8].split(";"):
                if t.startswith("c__"): cls=t[3:] or "NA"
            m[c[2]]={"gid":c[0],"type":c[1],"class":cls}
    return m

def deg_reactions(rxntbl):
    """category -> set(SEED rxn base ids) for gene-supported organosulfur degradation reactions."""
    cat2rxn={}
    with open(rxntbl,encoding="utf-8",errors="replace") as f:
        h=f.readline().rstrip("\n").split("\t"); idx={n:i for i,n in enumerate(h)}
        pi,di,si,qi=idx.get("pathway"),idx.get("dbhit"),idx.get("status"),idx.get("qseqid")
        for ln in f:
            c=ln.rstrip("\n").split("\t")
            if pi is None or di is None or pi>=len(c) or di>=len(c): continue
            pwy=c[pi].strip().strip("|"); db=c[di].strip()
            if pwy not in PWY2CAT or not db or db=="NA": continue
            status=c[si].strip() if (si is not None and si<len(c)) else ""
            qse=c[qi].strip() if (qi is not None and qi<len(c)) else ""
            if status=="good_blast" or (qse and qse!="NA"):
                cat2rxn.setdefault(PWY2CAT[pwy],set()).add(db)
    return cat2rxn

def main():
    meta=load_meta(); man={}
    with open(f"{RUN}/metadata/manifest.tsv") as f:
        for ln in f:
            c=ln.rstrip("\n").split("\t")
            if len(c)>=4: man[c[0]]={"gid":c[1],"type":c[2],"site":c[3]}
    rows=[]; nmodel=0
    for outkey in sorted(man):
        mp=glob.glob(f"{MODELS}/{outkey}/*-filled.xml"); rt=glob.glob(f"{MODELS}/{outkey}/*-all-Reactions.tbl")
        if not mp or not rt: continue
        try: m=cobra.io.read_sbml_model(mp[0])
        except Exception as e: sys.stderr.write(f"load {outkey}: {e}\n"); continue
        nmodel+=1
        cat2rxn=deg_reactions(rt[0])
        info=man[outkey]; cls=meta.get(outkey,{}).get("class","NA")
        maxbio=m.slim_optimize(); maxbio=maxbio if (maxbio==maxbio) else 0.0
        rxnids=set(r.id for r in m.reactions)
        # make organosulfur substrates available + require viability
        with m:
            bio=[r for r in m.reactions if r.objective_coefficient!=0]
            if maxbio>1e-6 and bio: bio[0].lower_bound=0.1*maxbio
            for met in list(m.metabolites):
                if met.id.endswith("_c0") and any(p in (met.name or "").lower() for p in ENV):
                    try: m.add_boundary(met,type="sink",lb=-10,ub=0,reaction_id="SRC_"+met.id)
                    except Exception: pass
            for cat,seeds in cat2rxn.items():
                present=[f"{s}_c0" for s in seeds if f"{s}_c0" in rxnids]
                gene_present=len(present)>0
                triggered=False; vmax=0.0
                if maxbio>1e-6:
                    for rid in present:
                        r=m.reactions.get_by_id(rid)
                        try:
                            m.objective=r; m.objective_direction="max"; vh=m.slim_optimize() or 0
                            m.objective_direction="min"; vl=m.slim_optimize() or 0
                            v=max(abs(vh),abs(vl))
                        except Exception: v=0
                        vmax=max(vmax,v)
                        if v>1e-6: triggered=True
                rows.append({"outkey":outkey,"gid":info["gid"],"site":info["site"],"type":info["type"],"class":cls,
                             "category":cat,"gene_supported_present":int(gene_present),
                             "flux_triggered":int(triggered),"vmax":round(vmax,3),"maxbio":round(maxbio,4)})
    print(f"models analyzed: {nmodel}")
    out=f"{RUN}/results"; os.makedirs(out,exist_ok=True)
    with open(f"{out}/fba_scav2.tsv","w",newline="") as fo:
        w=csv.DictWriter(fo,fieldnames=list(rows[0].keys()),delimiter="\t"); w.writeheader()
        for r in rows: w.writerow(r)
    cats=sorted(set(PWY2CAT.values()))
    bys={"S59":[d for d in man.values() if d["site"]=="S59"],"S60":[d for d in man.values() if d["site"]=="S60"]}
    n59=sum(1 for d in man.values() if d["site"]=="S59"); n60=sum(1 for d in man.values() if d["site"]=="S60")
    def frac(site,cat,key):
        gens=set(r["outkey"] for r in rows if r["site"]==site and r["category"]==cat and r[key])
        tot=len(set(r["outkey"] for r in rows if r["site"]==site))
        return len(gens)/max(1,tot)
    print(f"\n=== gene-supported organosulfur degradation reactions PRESENT (fraction of genomes) ===")
    print(f"{'category':18} S59 S60")
    for cat in cats: print(f"{cat:18} {frac('S59',cat,'gene_supported_present'):.3f} {frac('S60',cat,'gene_supported_present'):.3f}")
    print(f"\n=== FBA flux-TRIGGERED while viable (biomass>=10% max), gene-supported (fraction of genomes) ===")
    print(f"{'category':18} S59 S60")
    for cat in cats: print(f"{cat:18} {frac('S59',cat,'flux_triggered'):.3f} {frac('S60',cat,'flux_triggered'):.3f}")
    # genome-level any-scavenger
    def anyfrac(site,key):
        tot=set(r["outkey"] for r in rows if r["site"]==site)
        hit=set(r["outkey"] for r in rows if r["site"]==site and r[key] and r["category"] not in ("sulfoacetaldehyde","sulfoacetate"))
        return len(hit),len(tot)
    print("\n=== any environmental-organosulfur scavenging (excl. internal intermediates) ===")
    h59,t59=anyfrac("S59","flux_triggered"); h60,t60=anyfrac("S60","flux_triggered")
    print(f"Site59: {h59}/{t59} = {round(h59/max(1,t59),3)}   Site60: {h60}/{t60} = {round(h60/max(1,t60),3)}")
    print(f"\nwrote {out}/fba_scav2.tsv")

if __name__=="__main__": main()
