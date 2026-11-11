#!/usr/bin/env python3
import os, csv, glob, sys
import os
for _v in ('EQ_WORK_DIR',):
    if _v not in os.environ:
        raise SystemExit(f"set environment variable {_v} (see analyses-ibex/env.example.sh)")
W=os.path.expandvars('${EQ_WORK_DIR}/13_mobilome_contrast')

# metadata
meta={}
with open(W+'/metadata.tsv') as fh:
    r=csv.DictReader(fh,delimiter='\t')
    for row in r: meta[row['genome']]=row

def count_lines_data(path):
    if not os.path.isfile(path): return 0
    n=0
    with open(path) as fh:
        for i,ln in enumerate(fh):
            if i==0: continue
            if ln.strip(): n+=1
    return n

rows=[]
type_records=[]  # (genome, site, source, system_type)
for gen,m in meta.items():
    # DefenseFinder
    dfdir=W+'/df_out/'+gen
    sysf=glob.glob(dfdir+'/*_defense_finder_systems.tsv')
    n_sys=0; types=set(); df_ok=0
    if sysf:
        df_ok=1
        with open(sysf[0]) as fh:
            r=csv.DictReader(fh,delimiter='\t')
            for row in r:
                n_sys+=1
                t=row.get('type','').strip()
                if t:
                    types.add(t)
                    type_records.append((gen,m['site'],m['source'],t))
    n_types=len(types)

    # cctyper
    ccdir=W+'/cc_out/'+gen
    cc_ok=1 if os.path.isfile(ccdir+'/.done') else 0
    arr=ccdir+'/crisprs_all.tab'
    n_arrays=count_lines_data(arr)
    # spacers: count '>' across spacers/*.fa  (authoritative)
    n_spacers=0
    spdir=ccdir+'/spacers'
    if os.path.isdir(spdir):
        for fa in glob.glob(spdir+'/*.fa'):
            with open(fa) as fh:
                for ln in fh:
                    if ln.startswith('>'): n_spacers+=1
    # fallback: from crisprs_all.tab N_repeats column (spacers ~ N_repeats-1)
    if n_spacers==0 and os.path.isfile(arr):
        with open(arr) as fh:
            rr=csv.DictReader(fh,delimiter='\t')
            for row in rr:
                try:
                    nr=int(float(row.get('N_repeats','0')))
                    if nr>1: n_spacers+=nr-1
                except: pass
    # cas operons: typed (CRISPR_Cas.tab / cas_operons.tab) or putative
    cas_typed = count_lines_data(ccdir+'/cas_operons.tab')
    cas_put   = count_lines_data(ccdir+'/cas_operons_putative.tab')
    crispr_cas= count_lines_data(ccdir+'/CRISPR_Cas.tab')
    cas_present = 1 if (cas_typed>0 or cas_put>0 or crispr_cas>0) else 0

    gs=m['genome_size_bp']
    mbp = float(gs)/1e6 if gs not in ('','NA') else float('nan')
    comp=m['completeness']
    rows.append(dict(genome=gen, catalog_key=m['catalog_key'], site=m['site'], source=m['source'],
        cls=m['class'], completeness=comp, contamination=m['contamination'], genome_size_mbp=('%.3f'%mbp if mbp==mbp else 'NA'),
        df_ok=df_ok, n_defense_systems=n_sys, n_defense_types=n_types,
        cc_ok=cc_ok, n_crispr_arrays=n_arrays, n_spacers=n_spacers,
        cas_typed=cas_typed, cas_putative=cas_put, crispr_cas=crispr_cas, cas_present=cas_present,
        taxon=m['taxon']))

cols=['genome','catalog_key','site','source','cls','completeness','contamination','genome_size_mbp',
      'df_ok','n_defense_systems','n_defense_types','cc_ok','n_crispr_arrays','n_spacers',
      'cas_typed','cas_putative','crispr_cas','cas_present','taxon']
with open(W+'/per_genome_metrics.tsv','w') as o:
    o.write('\t'.join(cols)+'\n')
    for r in sorted(rows,key=lambda x:(x['site'],x['source'],x['genome'])):
        o.write('\t'.join(str(r[c.replace('class','cls') if c=='class' else c]) for c in cols)+'\n')

with open(W+'/type_records.tsv','w') as o:
    o.write('genome\tsite\tsource\tsystem_type\n')
    for rec in type_records: o.write('\t'.join(rec)+'\n')

df_done=sum(r['df_ok'] for r in rows); cc_done=sum(r['cc_ok'] for r in rows)
print('genomes=%d DF_done=%d cctyper_done=%d'%(len(rows),df_done,cc_done))
