#!/usr/bin/env python3
import os as _os  # reproduction patch: paths from environment (SCAV_RUN, EQ_GENOME_META); analysis logic unchanged
# Test the Site-59 organosulfur-scavenging hypothesis from gapsmith Pathways.tbl.
# Per-genome organosulfur catabolic pathway completeness, contrasted Site 59 vs 60,
# with per-GTDB-class breakdown to address the taxonomic-turnover confound.
import os, glob, statistics, math, csv
# reproduction patch: hard-coded cluster root removed
RUN=_os.environ.get("SCAV_RUN") or _os.sys.exit("set SCAV_RUN, see reproduction/env.example.sh")  # reproduction patch: was a hard-coded cluster path
MODELS=f"{RUN}/gapsmith_models"
META=_os.environ.get("EQ_GENOME_META") or _os.sys.exit("set EQ_GENOME_META, see reproduction/env.example.sh")  # reproduction patch: was a hard-coded cluster path

# curated organosulfur scavenging / catabolism pathways (MetaCyc ids) with category
TARGETS={
 "PWY-1263":"taurine","PWY-1264":"taurine","PWY0-981":"taurine","PWY-1541":"taurine",
 "PWY-6321":"taurine","PWY-7387":"taurine",
 "PWY-1281":"sulfoacetaldehyde","PWY-5982":"sulfoacetaldehyde","PWY-6718":"sulfoacetaldehyde",
 "PWY-6593":"sulfoacetate","PWY-2601":"isethionate","PWY-6642":"cysteate",
 "PWY-6616":"sulfolactate","PWY-6637":"sulfolactate","PWY-6638":"sulfolactate",
 "PWY-6641":"sulfolactate","PWY-6634":"sulfolactate",
 "PWY-6046":"DMSP","PWY-6049":"DMSP","PWY-6052":"DMSP","PWY-6056":"DMSP","PWY-6045":"DMSP",
 "PWY-6048":"DMSP","PWY-6072":"DMSP","PWY-6047":"DMS","PWY-6059":"DMS","PWY-6057":"DMS",
 "ALKANEMONOX-PWY":"sulfonate","DESULFONATION-PWY":"sulfonate","PWY-5165":"sulfonate",
 "PWY-6043":"sulfonate","PWY-6044":"sulfonate",
 "P542-PWY":"choline-sulfate","PWY-7446":"sulfoquinovose","PWY-7722":"sulfoquinovose",
 "CYSTEINE-DEG-PWY":"cys/met-deg","LCYSDEG-PWY":"cys/met-deg","PWY-5329":"cys/met-deg",
 "METHIONINE-DEG1-PWY":"cys/met-deg","PWY-701":"cys/met-deg","PWY-5082":"cys/met-deg",
 "PWY-5259":"methanethiol","PWY-5260":"methanethiol",
}
# inorganic S oxidation (sink/flux context; predict higher at Site 60)
INORG={"PWY-5278":"sulfite-ox","PWY-5279":"sulfate-red-diss","SO4ASSIM-PWY":"sulfate-assim",
       "PWY-5285":"sulfate-red","P222-PWY":"sulfide-ox","PWY-6683":"sulfur-ox",
       "PWY-5304":"sulfur-ox","THIOSULFOX-PWY":"thiosulfate-ox","PWY-5350":"thiosulfate"}

def load_meta():
    m={}
    with open(META,encoding="utf-8",errors="replace") as f:
        h=f.readline()
        for ln in f:
            c=ln.rstrip("\n").split("\t")
            if len(c)<9 or not c[0]: continue
            gid=c[0]; seq=c[2]; gtdb=c[8]
            cls="NA"
            for tok in gtdb.split(";"):
                if tok.startswith("c__"): cls=tok[3:] or "NA"
            gen="NA"
            for tok in gtdb.split(";"):
                if tok.startswith("g__"): gen=tok[3:] or "NA"
            m[seq]={"gid":gid,"type":c[1],"class":cls,"genus":gen}
    return m

def site_of(outkey,meta):
    # site from filename/seq token
    if "59" in outkey.split("_")[0] or "-59-" in outkey or "MR59" in outkey or outkey.find("59")>=0 and "60" not in outkey:
        pass
    return None

def parse_pathways(p):
    out={}
    with open(p,encoding="utf-8",errors="replace") as f:
        h=f.readline().rstrip("\n").split("\t")
        idx={n:i for i,n in enumerate(h)}
        for ln in f:
            c=ln.rstrip("\n").split("\t")
            if len(c)<5: continue
            pid=c[idx["ID"]].strip("|")
            try: comp=float(c[idx["Completeness"]] or 0)
            except: comp=0.0
            status=c[idx["Status"]] if idx.get("Status",99)<len(c) else ""
            out[pid]=(comp,status)
    return out

def main():
    meta=load_meta()
    # site from manifest (authoritative)
    man={}
    with open(f"{RUN}/metadata/manifest.tsv") as f:
        for ln in f:
            c=ln.rstrip("\n").split("\t")
            if len(c)>=4: man[c[0]]={"gid":c[1],"type":c[2],"site":c[3]}
    rows=[]
    done=0; missing=0
    for outkey,info in man.items():
        pw=glob.glob(f"{MODELS}/{outkey}/*-all-Pathways.tbl")
        if not pw: missing+=1; continue
        done+=1
        comp=parse_pathways(pw[0])
        md=meta.get(outkey,{})
        rec={"outkey":outkey,"site":info["site"],"type":info["type"],
             "class":md.get("class","NA"),"genus":md.get("genus","NA")}
        for pid in TARGETS: rec[pid]=comp.get(pid,(0,""))[0]
        for pid in INORG: rec["I_"+pid]=comp.get(pid,(0,""))[0]
        rows.append(rec)
    print(f"genomes with output: {done}  missing: {missing}")

    THR=66.0  # present if >=2/3 complete
    def positive(rec,ids): return sum(1 for pid in ids if rec.get(pid if not pid.startswith('I_') else pid,0)>=THR)
    # per-genome organosulfur score = # scavenging pathways >=THR
    for r in rows:
        r["os_score"]=sum(1 for pid in TARGETS if r[pid]>=THR)
        r["os_meancomp"]=statistics.mean([r[pid] for pid in TARGETS])
        r["inorg_ox"]=sum(1 for pid,cat in INORG.items() if cat.endswith("ox") and r["I_"+pid]>=THR)
    def grp(site): return [r for r in rows if r["site"]==site]
    S59,S60=grp("S59"),grp("S60")
    def summ(g,key): 
        v=[x[key] for x in g]; return (len(v),round(statistics.mean(v),3) if v else 0, round(statistics.pstdev(v),3) if len(v)>1 else 0)
    print("\n=== ORGANOSULFUR SCAVENGING: per-genome score (# pathways >=66% complete) ===")
    print(f"Site59 n,mean,sd: {summ(S59,'os_score')}")
    print(f"Site60 n,mean,sd: {summ(S60,'os_score')}")
    print(f"Site59 mean pathway completeness: {summ(S59,'os_meancomp')}")
    print(f"Site60 mean pathway completeness: {summ(S60,'os_meancomp')}")
    # Mann-Whitney U (normal approx) on os_score
    def mwu(a,b):
        comb=sorted([(v,0) for v in a]+[(v,1) for v in b])
        ranks={}; i=0
        # average ranks for ties
        vals=[v for v,_ in comb]; 
        rr=[0]*len(comb); i=0
        while i<len(comb):
            j=i
            while j+1<len(comb) and comb[j+1][0]==comb[i][0]: j+=1
            avg=(i+j)/2+1
            for k in range(i,j+1): rr[k]=avg
            i=j+1
        Ra=sum(rr[k] for k in range(len(comb)) if comb[k][1]==0)
        na,nb=len(a),len(b); Ua=Ra-na*(na+1)/2; Ub=na*nb-Ua
        U=min(Ua,Ub); mu=na*nb/2; sd=math.sqrt(na*nb*(na+nb+1)/12)
        z=(U-mu)/sd if sd>0 else 0
        from math import erf,sqrt
        p=2*(1-0.5*(1+erf(abs(z)/sqrt(2))))
        return round(z,3),round(p,5)
    print("MWU os_score Site59 vs Site60 (z,p):", mwu([r['os_score'] for r in S59],[r['os_score'] for r in S60]))

    print("\n=== per CATEGORY: fraction of genomes positive (>=66%) by site ===")
    cats=sorted(set(TARGETS.values()))
    print(f"{'category':18} S59_frac S60_frac  (S59 n=%d, S60 n=%d)"%(len(S59),len(S60)))
    for cat in cats:
        ids=[p for p,c in TARGETS.items() if c==cat]
        f59=sum(1 for r in S59 if any(r[p]>=THR for p in ids))/max(1,len(S59))
        f60=sum(1 for r in S60 if any(r[p]>=THR for p in ids))/max(1,len(S60))
        print(f"{cat:18} {f59:7.3f} {f60:7.3f}")

    print("\n=== CONFOUND CHECK: organosulfur score by GTDB class x site (classes at both sites) ===")
    classes={}
    for r in rows: classes.setdefault(r["class"],{"S59":[],"S60":[]})[r["site"]].append(r["os_score"])
    print(f"{'class':24} n59 mean59  n60 mean60")
    for cls,d in sorted(classes.items()):
        if d["S59"] and d["S60"]:
            print(f"{cls:24} {len(d['S59']):3d} {statistics.mean(d['S59']):5.2f}   {len(d['S60']):3d} {statistics.mean(d['S60']):5.2f}")

    print("\n=== INORGANIC S OXIDATION (sink vs flux): # ox pathways >=66% by site ===")
    print(f"Site59 inorg_ox mean: {summ(S59,'inorg_ox')}")
    print(f"Site60 inorg_ox mean: {summ(S60,'inorg_ox')}")

    # write full matrix
    out=f"{RUN}/results"; os.makedirs(out,exist_ok=True)
    with open(f"{out}/scavenging_matrix.tsv","w",newline="") as fo:
        cols=["outkey","gid","site","type","class","genus","os_score","os_meancomp","inorg_ox"]+list(TARGETS)+["I_"+p for p in INORG]
        w=csv.writer(fo,delimiter="\t"); w.writerow(cols)
        gidmap={r['outkey']:meta.get(r['outkey'],{}).get('gid','NA') for r in rows}
        for r in rows:
            w.writerow([r["outkey"],gidmap[r['outkey']],r["site"],r["type"],r["class"],r["genus"],
                        r["os_score"],round(r["os_meancomp"],2),r["inorg_ox"]]+
                       [r[p] for p in TARGETS]+[r["I_"+p] for p in INORG])
    print(f"\nwrote {out}/scavenging_matrix.tsv")

if __name__=="__main__": main()
