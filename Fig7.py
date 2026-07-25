#!/usr/bin/env python3
"""Fig. 7 - Soil resistome (CARD/RGI, contig-based) across the 8 agroecological hubs.
(A) ARG ORF hit counts (gene x sample) heatmap
(B) resistome by drug class (horizontal bars)
(C) resistome load per sample (bars coloured by pH; ARG richness above bar)
(D) resistance mechanism (horizontal bars)
Reads sheets of Data S3.xlsx; sample pH from Data S5.xlsx (sheet 'Metadata'). Outputs ../plots/Fig7.svg (+ png)."""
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
def sh(n): return read_sheet('Data S3',n)

PH={}
for r in read_sheet('Data S5','Metadata')[1:]: PH[str(r[0])]=r[1]
pcol={'Acidic':'#E69F00','Alkaline':'#0072B2'}

fig,axes=plt.subplots(2,2,figsize=(11.5,9.5))
fig.suptitle('Soil resistome (CARD/RGI, contig-based) across the 8 agroecological hubs',
             fontsize=13,fontweight='bold')

# A gene x sample heatmap (linear colour)
gm=sh('Gene x Sample matrix')
hdr=gm[0]; samples=[str(s) for s in hdr[1:-1]]
genes=[r[0] for r in gm[1:]]
M=np.array([[float(v) for v in r[1:-1]] for r in gm[1:]])
ax=axes[0,0]
Mm=np.ma.masked_where(M==0,M)
im=ax.imshow(Mm,aspect='auto',cmap='YlOrRd',vmin=0,vmax=M.max())
ax.set_xticks(range(len(samples))); ax.set_xticklabels(samples,rotation=45,ha='right',fontsize=8)
for t,s in zip(ax.get_xticklabels(),samples): t.set_color(pcol[PH[s]])
ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes,fontsize=8,fontstyle='italic')
for i in range(len(genes)):
    for j in range(len(samples)):
        if M[i,j]>0: ax.text(j,i,int(M[i,j]),ha='center',va='center',fontsize=6.5)
cb=fig.colorbar(im,ax=ax,fraction=0.046,pad=0.04); cb.set_label('ORF hits',fontsize=8)
ax.set_title('A  ARG ORF hit counts (gene x sample)',fontsize=10,fontweight='bold',loc='left')

# B drug class (horizontal, linear)
dc=sh('Drug class')[1:]
dc=sorted([r for r in dc if r[0]],key=lambda r:float(r[1]),reverse=True)
names=[str(r[0]) for r in dc]; hits=[float(r[1]) for r in dc]
cmapB=plt.cm.tab10(np.linspace(0,1,len(names)))
ax=axes[0,1]
ax.barh(range(len(names)),hits,color=cmapB,edgecolor='k',linewidth=0.4)
ax.set_yticks(range(len(names))); ax.set_yticklabels(names,fontsize=8); ax.invert_yaxis()
ax.set_xlabel('ORF hits'); ax.set_xlim(0,max(hits)*1.15)
for i,v in enumerate(hits): ax.text(v+max(hits)*0.01,i,int(v),va='center',fontsize=7.5)
ax.set_title('B  Resistome by drug class',fontsize=10,fontweight='bold',loc='left')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

# C per-sample load; richness above bar
ps=sh('Per-sample summary')[1:]
sm=[str(r[0]) for r in ps]; load=[float(r[1]) for r in ps]; rich=[int(r[2]) for r in ps]
ax=axes[1,0]
ax.bar(sm,load,color=[pcol[PH[s]] for s in sm],edgecolor='k',linewidth=0.6)
for i,(l,rr) in enumerate(zip(load,rich)): ax.text(i,l+1,str(rr),ha='center',fontsize=9)
ax.set_ylabel('Total ARG ORF hits'); ax.set_ylim(0,max(load)*1.18)
ax.set_xticks(range(len(sm))); ax.set_xticklabels(sm,rotation=45,ha='right',fontsize=8.5)
for t,s in zip(ax.get_xticklabels(),sm): t.set_color(pcol[PH[s]])
ax.legend(handles=[Patch(fc=pcol['Acidic'],label='Acidic'),Patch(fc=pcol['Alkaline'],label='Alkaline')],
          frameon=False,fontsize=8.5,ncol=2,loc='upper right')
ax.set_title('C  Resistome load per sample (n = ARG types above bar)',fontsize=10,fontweight='bold',loc='left')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

# D mechanism (horizontal bars)
me=sh('Mechanism')[1:]
me=sorted([r for r in me if r[0]],key=lambda r:float(r[1]),reverse=True)
mn=[str(r[0]) for r in me]; mh=[float(r[1]) for r in me]
ax=axes[1,1]
ax.barh(range(len(mn)),mh,color='#4C72B0',edgecolor='k',linewidth=0.4)
ax.set_yticks(range(len(mn))); ax.set_yticklabels(mn,fontsize=8.5); ax.invert_yaxis()
ax.set_xlabel('ORF hits'); ax.set_xlim(0,max(mh)*1.15)
for i,v in enumerate(mh): ax.text(v+max(mh)*0.01,i,int(v),va='center',fontsize=7.5)
ax.set_title('D  Resistance mechanism',fontsize=10,fontweight='bold',loc='left')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

fig.tight_layout(rect=[0,0,1,0.95])
fig.savefig(os.path.join(SVG,'Fig7.svg'),bbox_inches='tight',facecolor='white')
fig.savefig(os.path.join(SVG,'Fig7.png'),dpi=300,bbox_inches='tight',facecolor='white')
print('Fig7 done')
