from pathlib import Path
import sys, json, csv, importlib.util, subprocess, math
import numpy as np,pandas as pd,openpyxl
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
r=Path(sys.argv[1]);out=r/'revision-20261213';out.mkdir(exist_ok=True)
# Preserve all workbook values, correcting only author-confirmed labels and adding water temperature.
p=r/'Supplementary_Tables_S1_to_S15.xlsx';w=openpyxl.load_workbook(p)
for sh in w:
 if sh.title == "Table S14": continue
 for row in sh:
  for c in row:
   if isinstance(c.value,str):
    c.value=c.value.replace('60-MR-MD2','60-MR-MD1').replace('HPEM-15','HPEM-2').replace('HPEM-7','HPEM').replace('HPEM, SSEM, and OEM','HPEM, HPEM-2, and OEM')
s2=w['Table S2']; existing=[c.value for c in s2['A']]
if 'Water temperature' not in existing:s2.append(['Water temperature','°C',31.5,31.5,52.0])
s14=w['Table S14']
for row in s14:
 if isinstance(row[0].value,str) and '60-MD1 /' in row[0].value:
  row[0].value='60-MD1; 60-MR-MD2 (legacy amplicon label)';row[1].value='60-MR-MD1';row[4].value='Author-confirmed sediment sample. Raw filenames retain legacy identifiers; use this crosswalk for joins.'
if not any(row[0].value == 'Enrichment file label' for row in s14):
 s14.append(['Enrichment file label','Prepared medium','NaCl (g/L)','Provenance'])
 s14.append(['HPEM-7','HPEM',70,'Historical analysis identifier; author-confirmed recipe'])
 s14.append(['HPEM-15','HPEM-2',150,'Historical analysis identifier; author-confirmed recipe'])
 s14.append(['SSEM','Not a prepared medium',None,'Historical analysis label only; no independent SSEM formulation'])
w.save(p)
# Cross-check core quantities from member-level evidence.
g=pd.read_csv(r/'reproduction/E_bgc/results/gcf_table.tsv',sep='\t');m=g[g.regions>1]
assert len(g)==768 and len(m)==249
assert int((m.sites.str.contains(',')==False).sum())==189
pd.DataFrame([{'all_GCFs':len(g),'singletons':len(g)-len(m),'multi_member_GCFs':len(m),'multi_member_site_restricted':189,'multi_member_percent':100*189/len(m)}]).to_csv(out/'gcf_denominators.tsv',sep='\t',index=False)
s3=w['Table S3']; cols={s3.cell(3,c).value:c for c in range(3,8)};rows={s3.cell(i,1).value:i for i in range(4,s3.max_row+1)}
mineral=[]
for sample in ['59-MR-MD1','59-MR-MD2']:
 fe=float(s3.cell(rows['Fe'],cols[sample]).value);s=float(s3.cell(rows['S'],cols[sample]).value)
 mineral.append({'sample':sample,'Fe_g_kg':fe,'S_g_kg':s,'maximum_pyrite_sulfur_percent':100*fe/55.845*2*32.065/s,'S_relative_to_oasis':s/2.22})
pd.DataFrame(mineral).to_csv(out/'sulfur_budget.tsv',sep='\t',index=False)
# The outlier is low genus richness, not a shallow amplicon library.
es=pd.read_csv(r/'reproduction/D_profiles/results/es_summary.tsv',sep='\t');print(es.loc[es['sample']=='59-MD1'].to_string(index=False))
subprocess.run([sys.executable,str(r/'scripts/figure1_sites.py'),str(r)],check=True)
# Regenerate existing figures from the same archived inputs.
spec=importlib.util.spec_from_file_location('figures',r/'scripts/generate_clean_figures.py');mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
for fn in ['generate_fig6_phylo_and_pangenome','generate_fig7_sulfur','generate_fig9_plasmid_and_crossfeeding','generate_figS1_chemistry','generate_figS6_genus_bgc','generate_figS5_endemicity','generate_figS8b_mobilome']:
 print('RUN',fn,flush=True);getattr(mod,fn)()
for script in ['reproduction/D_profiles/scripts/60_figures.py','reproduction/D_profiles/scripts/75_figure_s3.py','reproduction/E_bgc/scripts/50_gcf_figure.py']:
 subprocess.run([sys.executable,str(r/script)],check=True)
print('OUTPUTS COMPLETE',flush=True)
