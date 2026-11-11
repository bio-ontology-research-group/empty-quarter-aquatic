import csv,hashlib,sys,os,subprocess
W=sys.argv[1]
xw=list(csv.DictReader(open(f'{W}/xw.tsv'),delimiter='\t'))
man={r['id']:r for r in csv.DictReader(open(f'{W}/manifest.tsv'),delimiter='\t') if r['kind']=='assembly'}
import os
for _v in ('EQ_RAKPR_DIR',):
    if _v not in os.environ:
        raise SystemExit(f"set environment variable {_v} (see analyses-ibex/env.example.sh)")
inp={r['genome_id']:r['genome_path'] for r in csv.DictReader(open(os.path.expandvars('${EQ_RAKPR_DIR}/inputs.tsv')),delimiter='\t')}
comp=str.maketrans('ACGTNacgtn','TGCANTGCAN')
def stats(p):
    seqs=[];cur=[]
    for l in open(p):
        if l[0]=='>':
            if cur: seqs.append(''.join(cur).upper())
            cur=[]
        else: cur.append(l.strip())
    if cur: seqs.append(''.join(cur).upper())
    hs=sorted(hashlib.md5(min(s,s.translate(comp)[::-1]).encode()).hexdigest() for s in seqs)
    return len(seqs),sum(map(len,seqs)),sorted(map(len,seqs),reverse=True)[:3],set(hs)
out=open(f'{W}/compare.tsv','w')
print('aquatic_key','rakpr_id','tier','aq_path','rak_path','aq_n','aq_bp','rak_n','rak_bp','identical_contig_set','shared_contig_md5','aq_top3','rak_top3','skani_ani','skani_af_aq','skani_af_rak',sep='\t',file=out)
for r in xw:
    k=r['aquatic_catalog_key'];g=r['rakpr_genome_id'];m=man.get(k) or man.get(k.replace('-','_'))
    ap=m['resolved_path'] if m else ''
    rp=inp.get(g,'')
    row=[k,g,r['rakpr_quality_tier'],ap,rp]
    if ap and rp and os.path.exists(ap) and os.path.exists(rp):
        a=stats(ap);b=stats(rp)
        f=['','','NA','NA','NA']
        row+=[a[0],a[1],b[0],b[1],a[3]==b[3],len(a[3]&b[3]),a[2],b[2],f[2],f[3],f[4]]
    else:
        row+=['NA']*11
    print(*row,sep='\t',file=out);out.flush()
