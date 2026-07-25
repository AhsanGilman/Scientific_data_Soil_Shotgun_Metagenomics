#!/usr/bin/env python3
"""Fig. 5 - Does pH structure the community, and do Archaea track it?
(A) per-domain Mantel association with pH (horizontal bars)
(B) pH-discriminant genera CLR heatmap (genera x pH class)
(C) ammonia-oxidising archaea vs pH (strip plot by pH class)
(D) domain relative abundance by pH (log bars)
Reads sheets of Data S2.xlsx. Outputs ../plots/Fig5.svg (+ png).

NOTE: Panel B uses the per-pH-class mean CLR (the discriminant summary in the shared file).
The original per-SAMPLE CLR heatmap (genera x 8 samples) needs the per-sample table."""
import os, csv, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
plt.rcParams['font.family']='Arial'
plt.rcParams['svg.fonttype']='none'

BASE=os.path.dirname(os.path.abspath(__file__))
SVG=BASE
FILES=BASE
from openpyxl import load_workbook
def read_sheet(book, name):
    wb=load_workbook(os.path.join(FILES,book+'.xlsx'),read_only=True,data_only=True)
    ws=wb[name]
    rows=[list(r) for r in ws.iter_rows(values_only=True)]
    wb.close()
    return rows
def sh(n): return read_sheet('Data S2',n)

fig,axes=plt.subplots(2,2,figsize=(11,9.5))
fig.suptitle('H2 | Does pH structure the community, and do Archaea track it?',fontsize=13,fontweight='bold')

domcol={'Bacteria':'#4C72B0','Archaea':'#DD8452','Fungi':'#55A868','Viruses':'#8172B2'}

# A per-domain Mantel (horizontal)
dm=sh('Domain_Mantel_pH')[1:]
doms=[r[0] for r in dm]; nfe=[int(r[1]) for r in dm]; mr=[float(r[2]) for r in dm]; mp=[float(r[3]) for r in dm]
ax=axes[0,0]
yy=np.arange(len(doms))
ax.barh(yy,mr,color=[domcol[d] for d in doms],edgecolor='k',linewidth=0.6)
ax.axvline(0,color='k',lw=0.8)
for i,(r,p,nf) in enumerate(zip(mr,mp,nfe)):
    ax.text(0.02 if r>=0 else 0.02, i, '  r=%.2f, p=%.3f (n=%d)'%(r,p,nf),va='center',fontsize=8)
ax.set_yticks(yy); ax.set_yticklabels(doms); ax.invert_yaxis()
ax.set_xlim(-0.45,0.45); ax.set_xlabel('Mantel r (community distance vs pH)')
ax.set_title('A  Per-domain association with pH (Mantel)',fontsize=10,fontweight='bold',loc='left')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

# B discriminant genera CLR heatmap (genera x [Acidic, Alkaline])
dg=sh('pH_discriminant_genera')[1:]
dg=[r for r in dg if r[0]]
dg=sorted(dg,key=lambda r:float(r[3]))
gen=[str(r[0]) for r in dg]
MB=np.array([[float(r[1]),float(r[2])] for r in dg])  # acidic, alkaline mean CLR
ax=axes[0,1]
vmax=np.abs(MB).max()
im=ax.imshow(MB,aspect='auto',cmap='RdBu_r',vmin=-vmax,vmax=vmax)
ax.set_xticks([0,1]); ax.set_xticklabels(['Acidic','Alkaline'],fontsize=9)
ax.set_yticks(range(len(gen))); ax.set_yticklabels(gen,fontsize=6.3,fontstyle='italic')
cb=fig.colorbar(im,ax=ax,fraction=0.06,pad=0.03); cb.set_label('mean CLR',fontsize=8); cb.ax.tick_params(labelsize=7)
ax.set_title('B  pH-discriminant genera (CLR)',fontsize=10,fontweight='bold',loc='left')

# C AOA strip plot by pH class
aoa=sh('AOA_per_sample')[1:]
sm=[r[0] for r in aoa]; php=[r[1] for r in aoa]; val=[float(r[2]) for r in aoa]
pos={'Acidic':0,'Alkaline':1}; pcol={'Acidic':'#E69F00','Alkaline':'#0072B2'}
ax=axes[1,0]
np.random.seed(1)
for s,p,v in zip(sm,php,val):
    xj=pos[p]+np.random.uniform(-0.09,0.09)
    ax.scatter(xj,v,s=70,c=pcol[p],edgecolors='k',linewidths=0.5,zorder=3)
    if v>0.5 or v<0.04 or p=='Alkaline': ax.annotate(s,(xj,v),fontsize=6.5,xytext=(5,0),textcoords='offset points')
for g in pos:
    vs=[v for v,p in zip(val,php) if p==g]
    if vs: ax.plot([pos[g]-0.18,pos[g]+0.18],[np.mean(vs)]*2,color=pcol[g],lw=2.2)
ax.set_xticks([0,1]); ax.set_xticklabels(['Acidic (n=6)','Alkaline (n=2)'])
ax.set_xlim(-0.5,1.5); ax.set_ylabel('Ammonia-oxidising archaea (% rel. abundance)')
ax.set_title('C  Ammonia-oxidising archaea vs pH',fontsize=10,fontweight='bold',loc='left')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

# D domain abundance by pH (log)
dom=sh('Domain_abundance_by_pH')[1:]
doms=[r[0] for r in dom]; ac=[float(r[1]) for r in dom]; al=[float(r[2]) for r in dom]
ax=axes[1,1]
yv=np.arange(len(doms)); w=0.38
b1=ax.bar(yv-w/2,ac,w,color='#E69F00',edgecolor='k',linewidth=0.5,label='Acidic')
b2=ax.bar(yv+w/2,al,w,color='#0072B2',edgecolor='k',linewidth=0.5,label='Alkaline')
ax.set_yscale('log'); ax.set_xticks(yv); ax.set_xticklabels(doms)
for bars,vals in [(b1,ac),(b2,al)]:
    for b,v in zip(bars,vals): ax.text(b.get_x()+b.get_width()/2,v*1.1,'%.2f'%v,ha='center',fontsize=7)
ax.set_ylabel('Mean rel. abundance (%, log)'); ax.legend(frameon=False,fontsize=8.5,ncol=2,loc='upper right')
ax.set_title('D  Domain relative abundance by pH',fontsize=10,fontweight='bold',loc='left')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

fig.tight_layout(rect=[0,0,1,0.95])
fig.savefig(os.path.join(SVG,'Fig5.svg'),bbox_inches='tight',facecolor='white')
fig.savefig(os.path.join(SVG,'Fig5.png'),dpi=300,bbox_inches='tight',facecolor='white')
print('Fig5 done')
