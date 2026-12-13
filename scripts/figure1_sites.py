from pathlib import Path
import sys,numpy as np,openpyxl
import matplotlib;matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
r=Path(sys.argv[1]);w=openpyxl.load_workbook(r/"Supplementary_Tables_S1_to_S15.xlsx");s2=w["Table S2"]
# Restore photographs and map from the author's slide, retaining original sampling markers.
im=np.asarray(Image.open(r/'figures/clean/slide-02.png').convert('RGB'));h,width=im.shape[:2]
def crop(box):
 x0,y0,x1,y1=box;return im[round(y0*h):round(y1*h),round(x0*width):round(x1*width)]
fig=plt.figure(figsize=(12,10))
a=fig.add_axes([.025,.74,.45,.23]);a.imshow(crop((.05,.025,.322,.257)));a.axis('off');a.text(-.03,1,'a',transform=a.transAxes,fontweight='bold',fontsize=15)
b=fig.add_axes([.025,.03,.45,.67]);b.imshow(crop((.05,.298,.322,.94)));b.axis('off');b.text(-.03,1,'b',transform=b.transAxes,fontweight='bold',fontsize=15)
# Use source data with a fully specified radial transform and the common site colours.
vals={str(s2.cell(i,1).value).strip():[s2.cell(i,c).value for c in (3,4,5)] for i in range(4,s2.max_row+1)}
keys=['conductivity','pH','Inorganic Carbon','Non purged total carbon','Total Nitrogen','Alkalinity','Ca','SO₄²⁻','Mg','K','Cl','Na']
labels=['Conductivity','pH','IC','TOC','TN','Alkalinity','Ca²⁺','SO₄²⁻','Mg²⁺','K⁺','Cl⁻','Na⁺']
ax=fig.add_axes([.57,.48,.37,.42],projection='polar');theta=np.linspace(0,2*np.pi,len(keys),endpoint=False)
for site,idx,color in [('Site 59',[0,1],'#0072B2'),('Site 60',[2],'#D55E00')]:
 v=np.log10(1+np.array([np.mean([float(vals[k][i]) for i in idx]) for k in keys]));ax.plot(np.r_[theta,theta[0]],np.r_[v,v[0]],color=color,label=site,marker='o',ms=3);ax.fill(np.r_[theta,theta[0]],np.r_[v,v[0]],color=color,alpha=.13)
ax.set_theta_offset(np.pi/2);ax.set_theta_direction(-1);ax.set_xticks(theta);ax.set_xticklabels(labels,fontsize=9);ax.tick_params(pad=7);ax.set_ylim(0,5.2);ax.set_yticks([1,2,3,4,5]);ax.set_yticklabels(['1','2','3','4','5'],fontsize=7);ax.legend(loc='upper right',bbox_to_anchor=(1.25,1.23),frameon=False);ax.text(-.12,1.1,'c',transform=ax.transAxes,fontweight='bold',fontsize=15)
fig.text(.54,.35,'Sampling points',fontsize=11,fontweight='bold')
for i,name in enumerate(['59-MR-WR1 · Pond 1 water','59-MR-MD1 · Pond 1 sediment','59-MR-SR1 · Shoreline soil','59-MR-WR2 · Pond 2 water','59-MR-MD2 · Pond 2 sediment','60-MR-WR1 · Oasis water','60-MR-MD1 · Oasis sediment','60-MR-BF1 · Oasis biofilm']):fig.text(.54,.32-i*.032,f'{i+1}  {name}',fontsize=10)
for ext in ['pdf','png']:fig.savefig(r/f'figures/clean/fig1_sites_restored.{ext}',dpi=220,bbox_inches='tight')
plt.close(fig)
