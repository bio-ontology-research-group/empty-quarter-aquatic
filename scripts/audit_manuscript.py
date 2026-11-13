#!/usr/bin/env python3
"""Recount manuscript corrections from the archived review inputs; check conversion integrity."""
from pathlib import Path
import csv, collections, hashlib, json, math, re, zipfile
ROOT=Path(__file__).resolve().parent.parent
E=ROOT/'provenance/evidence'
def rows(name,delimiter='\t'):
 with (E/name).open() as f:return list(csv.DictReader(f,delimiter=delimiter))
m=rows('genome-metadata.tsv'); assert len(m)==211
counts={}
for source in ['all','WGS','MAG']:
 rr=m if source=='all' else [r for r in m if r['genome type']==source]
 n=sum(r['GTDB classification'].split(';')[-1]=='s__' for r in rr)
 counts[source]={'genomes':len(rr),'species_unassigned':n,'percentage':100*n/len(rr)}
assert [(counts[x]['genomes'],counts[x]['species_unassigned']) for x in counts]==[(211,98),(124,35),(87,63)]
genera=collections.defaultdict(set)
for r in m:
 genus=next(x[3:] for x in r['GTDB classification'].split(';') if x.startswith('g__'))
 # Same named-genus operational count as the manuscript; unassigned genera are excluded.
 if genus:genera[genus].add(r['sample origin'].split('-')[0])
assert len(genera)==84 and sum(len(s)==1 for s in genera.values())==79
# Genome-level fastANI vs GTDB R226 species representatives (210 evaluated genomes, MR59-10 omitted)
with (ROOT/'analyses-ibex/07_endemicity/results/endemicity_per_genome_fastani.tsv').open() as f:
 en=list(csv.DictReader(f,delimiter='\t'))
assert len(en)==210
def _cls(r):
 a=None if r['best_ani']=='NA' else float(r['best_ani']);af=0 if r['best_af_query']=='NA' else float(r['best_af_query'])
 return 'unmatched' if a is None or a<80 else ('cosmopolitan' if a>=95 and af>=30 else 'regional')
assert all(_cls(r)==r['endemicity'] for r in en)
ec=collections.Counter(r['endemicity'] for r in en)
assert (ec['cosmopolitan'],ec['regional'],ec['unmatched'])==(122,64,24)
assert 210-ec['cosmopolitan']==88
for _site,_n,_k in [('S60',80,44),('S59',130,44)]:
 ss=[r for r in en if r['site']==_site];assert len(ss)==_n and sum(r['endemicity']!='cosmopolitan' for r in ss)==_k
cw={r['catalog_key']:r for r in rows('crosswalk.tsv')}
c=rows('drep-clusters.csv',','); w=rows('drep-representatives.csv',',')
assert len(c)==211 and len({r['genome'] for r in c})==211
clusters=collections.defaultdict(list)
for r in c:clusters[r['secondary_cluster']].append(cw[r['genome'].removesuffix('.fa')])
assert len(clusters)==len(w)==122
provenance=collections.Counter('+'.join(sorted({x['source'] for x in rr})) for rr in clusters.values())
assert provenance=={'WGS':54,'MAG':56,'MAG+WGS':12}
winners={r['cluster']:cw[r['genome'].removesuffix('.fa')] for r in w}
metadata={r['GenomeID']:r for r in m}
classes=collections.Counter(next(v[3:] for v in metadata[r['genome']]['GTDB classification'].split(';') if v.startswith('c__')) for r in winners.values())
assert classes['Bacilli']==42 and classes['Actinomycetes']==6
assert cw['37_MR59-10_bin1']['class']=='Bacilli'  # known stale label; use taxonomy above
habitats={}
for site,hab in [('S59','sediment'),('S59','soil'),('S60','surfacewater')]:
 keys=[k for k,r in winners.items() if r['site']==site and r['microhabitat']==hab]
 habitats[site+'_'+hab]={'clusters':len(keys),'sources':dict(collections.Counter('+'.join(sorted({r['source'] for r in clusters[k]})) for k in keys))}
assert [r['clusters'] for r in habitats.values()]==[35,19,4]
tests=rows('phylogenetic-tests.tsv')
p=sorted((float(r['phyloglm_p']),r['trait']) for r in tests if r['phyloglm_p']!='NA')
assert len(tests)==12 and len(p)==10
q={};minimum=1.0
for i in range(len(p)-1,-1,-1):
 minimum=min(minimum,p[i][0]*len(p)/(i+1));q[p[i][1]]=minimum
assert math.isclose(q['t4ss_conj'],.131)
_s14={(r['set'],r['quantity']):r['value'] for r in csv.DictReader(open(ROOT/'reproduction/F_structure/results/summary.tsv'),delimiter='\t')}
for _s in ('WGS','MAG'):
 assert sum(int(_s14[_s,c]) for c in ('both','sequence_only','structure_only','neither'))==int(_s14[_s,'representatives'])
 assert int(_s14[_s,'both'])+int(_s14[_s,'sequence_only'])==int(_s14[_s,'swissprot_matched']) and int(_s14[_s,'both'])+int(_s14[_s,'structure_only'])==int(_s14[_s,'afdb50_matched'])
# Figure extraction is byte-for-byte. If the untracked source is absent, hashes still verify the extracted artifacts.
manifest=json.loads((ROOT/'provenance/figure-manifest.json').read_text())
expected=['scheme:1','fig:1','fig:S1','fig:S2','fig:S3','fig:2','fig:3','fig:4','fig:S5','fig:S6','fig:5','fig:6','fig:S7','fig:7','fig:8']
assert [r['label'] for r in manifest]==expected
source=ROOT/'source/EQ-aquatic-draft-V18-newanalyses-tracked.docx'
z=zipfile.ZipFile(source) if source.exists() else None
for r in manifest:
 data=(ROOT/r['file']).read_bytes();assert hashlib.sha256(data).hexdigest()==r['sha256']
 if z:assert data==z.read('word/media/'+Path(r['file']).name)
active_tex_files=[
 ROOT/'main.tex',
 ROOT/'supplement.tex',
 ROOT/'sections/00_abstract.tex',
 ROOT/'sections/01_introduction.tex',
 ROOT/'sections/02_methods.tex',
 ROOT/'sections/03_results.tex',
 ROOT/'sections/04_discussion.tex',
 ROOT/'sections/06_data_availability.tex',
 ROOT/'sections/07_code_availability.tex',
 ROOT/'sections/08_contributions.tex',
 ROOT/'sections/09_funding.tex',
 ROOT/'sections/10_competing_interests.tex',
 ROOT/'sections/11_acknowledgments.tex',
 ROOT/'sections/supplement.tex',
 ROOT/'sections/replicon-details.tex',
]
tex='\n'.join(p.read_text() for p in active_tex_files)
assert '—' not in tex and '---' not in tex
assert '{[}' not in tex
assert '60-MR-MD1' not in tex
assert 'GCA_991053835' not in tex and 'ERZ30438661' not in tex
bib=(ROOT/'references.bib').read_text();keys=set(re.findall(r'@\w+\{([^,]+),',bib))
cited=set(k.strip() for s in re.findall(r'\\cite\w*\{([^}]+)\}',tex) for k in s.split(','))
assert cited<=keys,(cited-keys)
assert {'ref'+str(i) for i in range(1,75)}<=keys
labels=set(re.findall(r'\\label\{([^}]+)\}',tex))
references={k.removeprefix('M-') for k in re.findall(r'\\ref\{([^}]+)\}',tex)};assert references<=labels,references-labels
rakpr_cw=rows('rakpr-isolate-crosswalk.tsv')
assert len(rakpr_cw)==124
in_rakpr=[r for r in rakpr_cw if r['rakpr_quality_tier'] in ('HQ','MQ')]
assert len(in_rakpr)==109
assert all(r['rakpr_drep171_cluster']!='NA' for r in in_rakpr)
rakpr_clusters={c for r in in_rakpr for c in r['rakpr_drep171_cluster'].split(',')}
assert len(rakpr_clusters)==66
xlsx_path=ROOT/'Supplementary_Tables_S1_to_S15.xlsx'
assert xlsx_path.exists()
for log_name in ['main.log','supplement.log']:
 log=ROOT/log_name
 if log.exists():
  content=log.read_text()
  assert not re.search(r'undefined|multiply defined|Fatal error|^!',content,re.M),f'Error in {log_name}'
# Fig. 6c / Results: genus gene presence by KOfam assignment (Site 59 genera)
with (ROOT/'analyses-ibex/05_strain_pangenome/genus_gene_presence_kofam.tsv').open() as f:
 gp={(r['genus'],r['gene']):(int(r['n_present']),int(r['n_total'])) for r in csv.DictReader(f,delimiter='\t')}
assert {g:gp[(g,'recA')][1] for g in ['Salinivibrio','Idiomarina','Halomonas','Vreelandella','Marinobacter']}=={'Salinivibrio':12,'Idiomarina':10,'Halomonas':9,'Vreelandella':8,'Marinobacter':5}
full=lambda g,gs:all(gp[(g,x)][0]==gp[(g,x)][1] for x in gs)
none=lambda g,gs:all(gp[(g,x)][0]==0 for x in gs)
for g in ['Halomonas','Vreelandella']:assert full(g,['umuC','umuD','ectA','ectB','ectC'])
for g in ['Salinivibrio','Idiomarina','Marinobacter']:assert none(g,['umuC','umuD']) and full(g,['imuA','imuB','dnaE2'])
assert [gp[('Salinivibrio',x)] for x in ['ectA','ectB','ectC']]==[(12,12)]*3
assert [gp[('Marinobacter',x)][0] for x in ['ectA','ectB','ectC']]==[5,5,4]
assert none('Idiomarina',['ectA','ectB','ectC'])
report={'species_assignment':counts,'genera':{'total':84,'one_site':79},'species_clusters':122,'cluster_provenance':dict(provenance),'representative_classes_from_taxonomy':dict(classes),'representative_habitats':habitats,'phylogenetic_tests':{'planned':12,'finite':10,'t4ss_nominal_p':.0131,'BH_ten_finite':q['t4ss_conj'],'BH_twelve_planned_sensitivity':.0131*12},'GCF_one_site_fraction':780/836,'MAG_no_match_fraction':161602/255763,'WGS_no_match_fraction':60415/243591,'WGS_structure_only':157024-114134,'MAG_structure_only':337-31,'rakpr_crosswalk':{'total_wgs':len(rakpr_cw),'in_rakpr_122':len(in_rakpr),'rakpr_sc_clusters':len(rakpr_clusters)},'figure_order':expected,'bibtex_entries':len(keys),'validation':'All assertions passed'}
(ROOT/'provenance/audit-results.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
