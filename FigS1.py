#!/usr/bin/env python3
"""Fig. S1 - Analytical (Hurlbert) rarefaction curves for the 8 soil metagenomes.
Expected feature richness E[S] as a function of the number of reads subsampled,
coloured by soil pH class.
Feature abundances from Data S6.xlsx (sheet 'Feature table'); sample pH from Data S5.xlsx (sheet 'Metadata').
Outputs ../plots/FigS1.svg (+ png)."""
import os, csv, math, numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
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

_df=pd.read_excel(os.path.join(FILES,'Data S6.xlsx'),sheet_name='Feature table',index_col=0)
_tc=['Kingdom','Phylum','Class','Order','Family','Genus','Species','Lineage']
otu=_df.drop(columns=_tc)
META={}
for r in read_sheet('Data S5','Metadata')[1:]: META[str(r[0])]=r[1]   # pH per sample
phcol={'Acidic':'#E69F00','Alkaline':'#0072B2'}
lg=np.frompyfunc(math.lgamma,1,1)

def rarefy(counts,depths):
    c=counts[counts>0].astype(float); N=c.sum()
    A=np.array(lg(N-c+1),dtype=float)
    lgN1=math.lgamma(N+1)
    out=[]
    for m in depths:
        if m<=0: out.append(0.0); continue
        if m>=N: out.append(len(c)); continue
        valid=(N-c-m)>=0
        term=np.zeros(len(c))
        Bv=np.array(lg(N-c[valid]-m+1),dtype=float)
        logp=A[valid]-Bv-lgN1+math.lgamma(N-m+1)
        term[valid]=np.exp(logp)
        out.append(float(np.sum(1.0-term)))
    return out

ORDER=['AEZ-2','AEZ-11','AEZ-13','AEZ-18','AEZ-20','AEZ-23','AEZ-26','AEZ-29']
fig,ax=plt.subplots(figsize=(8.5,6))
maxN=int(otu.sum(axis=0).max())
for s in ORDER:
    counts=otu[s].values
    N=int(counts.sum())
    depths=np.unique(np.concatenate([np.linspace(0,N,35).astype(int),[N]]))
    y=rarefy(counts,depths)
    ax.plot(depths,y,color=phcol[META[s]],lw=1.6,alpha=0.9)
    ax.text(depths[-1]*1.005,y[-1],s,fontsize=7.5,va='center',color=phcol[META[s]])
ax.set_xlabel('Number of reads subsampled'); ax.set_ylabel('Expected feature richness  E[S]')
ax.set_title('Analytical rarefaction of soil metagenomes (coloured by soil pH)',fontsize=12,fontweight='bold')
ax.set_xlim(0,maxN*1.08)
ax.legend(handles=[Line2D([0],[0],color=phcol['Acidic'],lw=2,label='Acidic (n=6)'),
                   Line2D([0],[0],color=phcol['Alkaline'],lw=2,label='Alkaline (n=2)')],
          frameon=False,fontsize=9,loc='lower right')
for sp in ('top','right'): ax.spines[sp].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(SVG,'FigS1.svg'),bbox_inches='tight',facecolor='white')
fig.savefig(os.path.join(SVG,'FigS1.png'),dpi=300,bbox_inches='tight',facecolor='white')
print('FigS1 done')
