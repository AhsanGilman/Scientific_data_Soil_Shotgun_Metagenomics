#!/usr/bin/env python3
"""Fig. S2 - Hierarchical clustering (UPGMA) of the 8 soil metagenomes.
(A) dendrogram from Euclidean distances in PCoA1-2 space (proxy for Aitchison distance)
(B) accompanying pairwise-distance matrix heatmap
Reads Data S2.xlsx (sheet PCoA_coordinates). Outputs ../plots/FigS2.svg (+ png).

NOTE: distances are computed in the shared PCoA-coordinate space (the ordination provided
in the data files), which is a proxy for the full Aitchison distance matrix."""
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

coord=read_sheet('Data S2','PCoA_coordinates')[1:]
samples=[r[0] for r in coord]; ph=[r[1] for r in coord]
X=np.array([[float(r[4]),float(r[5])] for r in coord])
n=len(samples)
D=np.sqrt(((X[:,None,:]-X[None,:,:])**2).sum(-1))
phcol={'Acidic':'#E69F00','Alkaline':'#0072B2'}

# UPGMA
dist={(i,j):D[i,j] for i in range(n) for j in range(i+1,n)}
clusters={i:[i] for i in range(n)}; heights={i:0.0 for i in range(n)}
pos={i:float(k) for k,i in enumerate(range(n))}  # placeholder
active=list(range(n)); nxt=n; xpos={}; order_leaves=[]
def cd(a,b): return dist[(a,b)] if (a,b) in dist else dist[(b,a)]
links=[]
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
    clusters[nxt]=clusters[a]+clusters[b]; heights[nxt]=bd/2
    links.append((a,b,nxt,bd)); active=[c for c in active if c not in (a,b)]+[nxt]; nxt+=1
leaf_order=clusters[active[0]]
xpos={leaf:k for k,leaf in enumerate(leaf_order)}

fig,(ax,ax2)=plt.subplots(1,2,figsize=(13,6),gridspec_kw={'width_ratios':[1.15,1]})
fig.suptitle('Hierarchical clustering (UPGMA) of the 8 soil metagenomes',fontsize=13,fontweight='bold')
cx={}
for a,b,parent,d in links:
    xa=xpos[a] if a<n else cx[a]; xb=xpos[b] if b<n else cx[b]
    ha=0 if a<n else heights[a]; hb=0 if b<n else heights[b]
    yv=d/2
    ax.plot([xa,xa],[ha,yv],color='0.3',lw=1.3); ax.plot([xb,xb],[hb,yv],color='0.3',lw=1.3)
    ax.plot([xa,xb],[yv,yv],color='0.3',lw=1.3); cx[parent]=(xa+xb)/2
for leaf,xp in xpos.items():
    ax.scatter(xp,0,s=90,color=phcol[ph[leaf]],edgecolors='k',linewidths=0.6,zorder=3)
ax.set_xticks(range(n)); ax.set_xticklabels([samples[leaf_order[k]] for k in range(n)],rotation=45,ha='right',fontsize=9)
for t,k in zip(ax.get_xticklabels(),range(n)): t.set_color(phcol[ph[leaf_order[k]]])
ax.set_ylabel('Linkage distance (UPGMA)'); ax.set_title('A',fontsize=11,fontweight='bold',loc='left')
for sp in ('top','right'): ax.spines[sp].set_visible(False)
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([0],[0],marker='o',color='w',markerfacecolor=phcol['Acidic'],markeredgecolor='k',markersize=9,label='Acidic'),
                   Line2D([0],[0],marker='o',color='w',markerfacecolor=phcol['Alkaline'],markeredgecolor='k',markersize=9,label='Alkaline')],
          frameon=False,fontsize=9,loc='upper right')

oi=leaf_order
Do=D[np.ix_(oi,oi)]
im=ax2.imshow(Do,cmap='viridis')
ax2.set_xticks(range(n)); ax2.set_xticklabels([samples[i] for i in oi],rotation=45,ha='right',fontsize=8.5)
ax2.set_yticks(range(n)); ax2.set_yticklabels([samples[i] for i in oi],fontsize=8.5)
for t,i in zip(ax2.get_xticklabels(),oi): t.set_color(phcol[ph[i]])
for t,i in zip(ax2.get_yticklabels(),oi): t.set_color(phcol[ph[i]])
cb=fig.colorbar(im,ax=ax2,fraction=0.046,pad=0.04); cb.set_label('Pairwise distance (PCoA space)',fontsize=9)
ax2.set_title('B',fontsize=11,fontweight='bold',loc='left')
fig.tight_layout(rect=[0,0,1,0.95])
fig.savefig(os.path.join(SVG,'FigS2.svg'),bbox_inches='tight',facecolor='white')
fig.savefig(os.path.join(SVG,'FigS2.png'),dpi=300,bbox_inches='tight',facecolor='white')
print('FigS2 done')
