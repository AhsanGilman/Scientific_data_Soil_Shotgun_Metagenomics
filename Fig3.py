#!/usr/bin/env python3
"""Fig. 3 - Aitchison PCoA of soil microbial communities + PERMANOVA variance partitioning.
(A) PCoA coloured by pH, (B) by SOM, (C) by texture -- each with convex-hull group envelopes
and a PERMANOVA R2/p annotation; (D) horizontal PERMANOVA R2 bars.
Reads Data S2.xlsx (sheet PCoA_coordinates), Data S2.xlsx (sheet PCoA_variance), Data S2.xlsx (sheet PERMANOVA).
Outputs ../plots/Fig3.svg (+ png)."""
import os, csv, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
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
def sheet(name): return read_sheet('Data S2',name)

coord=sheet('PCoA_coordinates')[1:]
samples=[r[0] for r in coord]
ph=[r[1] for r in coord]; som=[r[2] for r in coord]
tex=[str(r[3]).replace('_',' ') for r in coord]
x=np.array([float(r[4]) for r in coord]); y=np.array([float(r[5]) for r in coord])
var=sheet('PCoA_variance')[1:]
v1=float(var[0][2]); v2=float(var[1][2])
perm=sheet('PERMANOVA')[1:]
pmap={str(r[0]):(float(r[1]),float(r[3])) for r in perm}

pal_ph={'Acidic':'#E69F00','Alkaline':'#0072B2'}
pal_som={'Low':'#009E73','Medium':'#CC79A7'}
pal_tex={'Loam':'#0072B2','Silt Loam':'#E69F00','Silty Clay Loam':'#009E73','Clay Loam':'#CC79A7'}

def hull(px,py):
    pts=sorted(set(zip(px,py)))
    if len(pts)<3: return None
    def cross(o,a,b): return (a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])
    lo=[]
    for p in pts:
        while len(lo)>=2 and cross(lo[-2],lo[-1],p)<=0: lo.pop()
        lo.append(p)
    up=[]
    for p in reversed(pts):
        while len(up)>=2 and cross(up[-2],up[-1],p)<=0: up.pop()
        up.append(p)
    return lo[:-1]+up[:-1]

fig,axes=plt.subplots(2,2,figsize=(11,9.5))
fig.suptitle('Aitchison PCoA of soil microbial communities across 8 agroecological hubs',
             fontsize=13,fontweight='bold')

def panel(ax,groups,pal,title,key):
    for g,c in pal.items():
        idx=[i for i,val in enumerate(groups) if val==g]
        if not idx: continue
        h=hull(x[idx],y[idx])
        if h:
            hx=[p[0] for p in h]+[h[0][0]]; hy=[p[1] for p in h]+[h[0][1]]
            ax.fill(hx,hy,color=c,alpha=0.18,zorder=1)
        ax.scatter(x[idx],y[idx],s=120,c=c,edgecolors='k',linewidths=0.6,label=g,zorder=3)
    for i,s in enumerate(samples):
        ax.annotate(s,(x[i],y[i]),fontsize=6.5,xytext=(4,3),textcoords='offset points',color='0.35')
    ax.axhline(0,color='0.85',lw=0.8); ax.axvline(0,color='0.85',lw=0.8)
    ax.set_xlabel('PCoA1 (%.1f%%)'%v1); ax.set_ylabel('PCoA2 (%.1f%%)'%v2)
    ax.set_title(title,fontsize=11,fontweight='bold',loc='left')
    ax.legend(frameon=False,fontsize=8.5,ncol=min(len(pal),4),loc='upper center',bbox_to_anchor=(0.5,1.12))
    r2v,pv=pmap[key]
    ax.text(0.98,0.97,'PERMANOVA\nR$^2$=%.2f, p=%.3f'%(r2v,pv),transform=ax.transAxes,
            ha='right',va='top',fontsize=8,bbox=dict(boxstyle='round',fc='white',ec='0.7'))
    for sp in ('top','right'): ax.spines[sp].set_visible(False)

panel(axes[0,0],ph,pal_ph,'A',  'pH')
panel(axes[0,1],som,pal_som,'B','SOM')
panel(axes[1,0],tex,pal_tex,'C','Texture')

ax=axes[1,1]
order=['pH','SOM','Texture']
barcol={'pH':'#D55E00','SOM':'#009E73','Texture':'#E69F00'}
yy=np.arange(len(order))
ax.barh(yy,[pmap[k][0] for k in order],color=[barcol[k] for k in order],edgecolor='k',linewidth=0.6)
for i,k in enumerate(order):
    r2v,pv=pmap[k]; ax.text(r2v+0.01,i,'R$^2$=%.2f, p=%.3f'%(r2v,pv),va='center',fontsize=8.5)
ax.set_yticks(yy); ax.set_yticklabels(order); ax.invert_yaxis()
ax.set_xlim(0,0.68); ax.set_xlabel('PERMANOVA R$^2$')
ax.set_title('D',fontsize=11,fontweight='bold',loc='left')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

fig.tight_layout(rect=[0,0,1,0.95])
fig.savefig(os.path.join(SVG,'Fig3.svg'),bbox_inches='tight',facecolor='white')
fig.savefig(os.path.join(SVG,'Fig3.png'),dpi=300,bbox_inches='tight',facecolor='white')
print('Fig3 done')
