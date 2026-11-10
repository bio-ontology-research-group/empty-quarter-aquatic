"""Figure 1: sampling design and Table 1 chemistry; descriptive, no site replication test."""
from pathlib import Path
import json,hashlib
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
ROOT=Path(__file__).resolve().parents[1]
values=[('Conductivity',216.2,231.4,10.65),('Sodium',71.,79.9,1.55),('Chloride',103.7,121.1,2.22),('Sulfate',11.07,11.92,2.23),('Total nitrogen',168.2,193.5,6.22),('Organic carbon',21.2,25.6,9.07)]
fig,(a,b)=plt.subplots(1,2,figsize=(10,4.4),gridspec_kw={'width_ratios':[1.05,1]})
a.set(xlim=(0,1),ylim=(0,1));a.axis('off');a.set_title('a  Eight specimens from two water bodies',loc='left',fontsize=11)
for y,title,detail,col in [(.70,'Site 59: hypersaline ponds','2 surface waters\n2 subaqueous sediments\n1 shoreline soil','#0072B2'),(.25,'Site 60: sulfidic oasis','1 surface water\n1 sediment\n1 biofilm','#009E73')]:
 a.add_patch(FancyBboxPatch((.02,y-.16),.94,.31,boxstyle='round,pad=.02',edgecolor=col,facecolor='white',lw=1.5))
 a.text(.06,y+.08,title,weight='bold',color=col,fontsize=11)
 a.text(.06,y-.015,detail,va='top',fontsize=10,linespacing=1.5)
b.set_title('b  Surface-water chemistry',loc='left',fontsize=11)
for i,(name,lo,hi,ref) in enumerate(values):
 y=len(values)-1-i;b.plot([lo/ref,hi/ref],[y,y],color='#0072B2',lw=3);b.scatter([lo/ref,hi/ref],[y,y],color='#0072B2',s=20)
b.set_yticks(range(len(values)),[r[0] for r in values[::-1]]);b.set_xscale('log');b.set_xlim(.8,70);b.set_xticks([1,2,5,10,20,50],['1','2','5','10','20','50']);b.axvline(1,color='#777',ls='--',lw=.8)
b.set_xlabel('Site 59 / Site 60 concentration or conductivity');b.spines[['top','right']].set_visible(False);b.grid(axis='x',alpha=.2)
fig.tight_layout();fig.savefig(ROOT/'figures/clean/fig1_environment_summary.pdf');fig.savefig(ROOT/'figures/clean/fig1_environment_summary.png',dpi=180)
(ROOT/'provenance/environment-summary-inputs.json').write_text(json.dumps({'source':'Table 1, sections/03_results.tex','columns':['variable','site59_min','site59_max','site60'],'values':values,'interpretation':'ranges of two pond observations relative to one oasis observation; no inferential interval'},indent=2))
