#!/usr/bin/env python3
"""Fig. 2 - Heatmap of the 30 most abundant bacterial genera across edaphic gradients.
Reads Data S1.xlsx (sheet Bacteria) (genus section). Outputs ../plots/Fig2.svg (+ png)."""
import os, csv, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import matplotlib.gridspec as gridspec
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

rows=read_sheet('Data S1','Bacteria')

# genus section: header 'Genus' then data; groups keyed by (name col, value col)
start=528
groups=[('Overall',0,1),('Acidic',3,4),('Alkaline',6,7),('Low',9,10),
        ('Medium',12,13),('Clay Loam',15,16),('Loam',18,19),
        ('Silt Loam',21,22),('Silty Clay Loam',24,25)]
gdict={g[0]:{} for g in groups}
for r in rows[start:]:
    c0=r[0]
    if c0 is None or str(c0).startswith('====='):
        break
    for name,ni,vi in groups:
        nm=r[ni]
        if nm is None: continue
        nm=str(nm).strip()
        try: val=float(r[vi])
        except (TypeError,ValueError): continue
        if nm and nm.lower() not in ('unclassified','none',''):
            gdict[name][nm]=val

top=[k for k,_ in sorted(gdict['Overall'].items(),key=lambda x:-x[1])[:30]]
col_order=['Acidic','Alkaline','Low','Medium','Clay Loam','Loam','Silt Loam','Silty Clay Loam']
col_var=['pH','pH','SOM','SOM','Texture','Texture','Texture','Texture']
M=np.array([[gdict[c].get(g,0.0) for c in col_order] for g in top])
log=np.log10(M+0.01)
z=(log-log.mean(1,keepdims=True))/(log.std(1,keepdims=True)+1e-9)

def leaf_order(X):
    n=X.shape[0]
    D=np.sqrt(((X[:,None,:]-X[None,:,:])**2).sum(-1)); np.fill_diagonal(D,np.inf)
    clusters={i:[i] for i in range(n)}
    dist={(i,j):D[i,j] for i in range(n) for j in range(i+1,n)}
    active=list(range(n)); nxt=n
    def cd(a,b): return dist[(a,b)] if (a,b) in dist else dist[(b,a)]
    while len(active)>1:
        best=None; bd=np.inf
        for ii in range(len(active)):
            for jj in range(ii+1,len(active)):
                a,b=active[ii],active[jj]; d=cd(a,b)
                if d<bd: bd=d; best=(a,b)
        a,b=best; na,nb=len(clusters[a]),len(clusters[b])
        for c in active:
            if c in (a,b): continue
            dist[(min(nxt,c),max(nxt,c))]=(cd(a,c)*na+cd(b,c)*nb)/(na+nb)
        clusters[nxt]=clusters[a]+clusters[b]
        active=[c for c in active if c not in (a,b)]+[nxt]; nxt+=1
    return clusters[active[0]]

ro=leaf_order(z); zo=z[ro]; labels=[top[i] for i in ro]
varpal={'pH':'#009E73','SOM':'#CC79A7','Texture':'#D55E00'}
fig=plt.figure(figsize=(8.2,11))
gs=gridspec.GridSpec(2,2,height_ratios=[0.5,26],width_ratios=[40,1.2],hspace=0.02,wspace=0.04)
ax_v=fig.add_subplot(gs[0,0]); ax=fig.add_subplot(gs[1,0]); cax=fig.add_subplot(gs[1,1])
for xi,v in enumerate(col_var):
    ax_v.add_patch(plt.Rectangle((xi,0),1,1,color=varpal[v]))
ax_v.set_xlim(0,len(col_var)); ax_v.set_ylim(0,1); ax_v.axis('off')
ax_v.set_title('Relative abundance of the 30 most abundant bacterial genera across edaphic gradients',
               fontsize=11.5,fontweight='bold',pad=10)
im=ax.imshow(zo,aspect='auto',cmap='RdBu_r',vmin=-2,vmax=2)
ax.set_xticks(np.arange(len(col_order))); ax.set_xticklabels(col_order,rotation=45,ha='right',fontsize=9)
ax.set_yticks(np.arange(len(labels))); ax.set_yticklabels(labels,fontsize=8,fontstyle='italic')
ax.set_xticks(np.arange(-.5,len(col_order),1),minor=True)
ax.set_yticks(np.arange(-.5,len(labels),1),minor=True)
ax.grid(which='minor',color='white',linewidth=0.5); ax.tick_params(which='minor',length=0)
for xsep in (1.5,3.5): ax.axvline(xsep,color='black',linewidth=1.6)
cb=fig.colorbar(im,cax=cax); cb.set_label('Row z-score (log10 relative abundance)',fontsize=9)
cb.ax.tick_params(labelsize=8)
handles=[Patch(facecolor=varpal[k],label=k) for k in varpal]
ax.legend(handles=handles,title='Metadata',bbox_to_anchor=(1.19,1.02),loc='upper left',
          frameon=False,fontsize=9,title_fontsize=9)
fig.savefig(os.path.join(SVG,'Fig2.svg'),bbox_inches='tight',facecolor='white')
fig.savefig(os.path.join(SVG,'Fig2.png'),dpi=300,bbox_inches='tight',facecolor='white')
print('Fig2 done')
