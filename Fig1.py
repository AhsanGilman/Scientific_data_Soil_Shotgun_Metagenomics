#!/usr/bin/env python3
"""Fig. 1 - Alpha diversity of the 8 agroecological-zone soil metagenomes.
Row 1 = Observed richness (features detected); Row 2 = Shannon diversity (H').
Columns = grouping by soil pH class, SOM class, and texture class.
Boxplots + jittered per-sample points; permutation p-value per panel.
Sample metadata read from Data S5.xlsx (sheet 'Metadata'); feature abundances from Data S6.xlsx (sheet 'Feature table').
Outputs ../plots/Fig1.svg (+ png)."""
import os, csv, numpy as np, pandas as pd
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

# --- sample metadata from Data S5.xlsx (sheet 'Metadata'): (pH, SOM, Texture) ---
META={}
for r in read_sheet('Data S5','Metadata')[1:]:
    META[str(r[0])]=(r[1],r[2],r[3])

_df=pd.read_excel(os.path.join(FILES,'Data S6.xlsx'),sheet_name='Feature table',index_col=0)
_tc=['Kingdom','Phylum','Class','Order','Family','Genus','Species','Lineage']
otu=_df.drop(columns=_tc)
samples=list(otu.columns)

# --- alpha metrics per sample ---
rich={}; shan={}
for s in samples:
    c=otu[s].values.astype(float); c=c[c>0]
    rich[s]=len(c)
    p=c/c.sum(); shan[s]=float(-(p*np.log(p)).sum())

phcol={'Acidic':'#E69F00','Alkaline':'#0072B2'}
somcol={'Low':'#009E73','Medium':'#CC79A7'}
texcol={'Loam':'#56B4E9','Silt Loam':'#CC79A7','Silty Clay Loam':'#F0E442','Clay Loam':'#999999'}

def perm_p_2(a,b,nperm=10000,seed=1):
    rng=np.random.default_rng(seed); a=np.array(a,float); b=np.array(b,float)
    obs=abs(a.mean()-b.mean()); pool=np.concatenate([a,b]); na=len(a); cnt=0
    for _ in range(nperm):
        rng.shuffle(pool)
        if abs(pool[:na].mean()-pool[na:].mean())>=obs-1e-12: cnt+=1
    return (cnt+1)/(nperm+1)
def perm_p_k(groups,nperm=10000,seed=1):
    groups=[np.array(g,float) for g in groups if len(g)>0]
    rng=np.random.default_rng(seed)
    allv=np.concatenate(groups); labs=np.concatenate([[i]*len(g) for i,g in enumerate(groups)])
    k=len(groups)
    def F(v,l):
        gm=v.mean(); sb=sum(len(v[l==i])*(v[l==i].mean()-gm)**2 for i in range(k))
        sw=sum(((v[l==i]-v[l==i].mean())**2).sum() for i in range(k))
        return (sb/(k-1))/(sw/(len(v)-k)+1e-12)
    obs=F(allv,labs); cnt=0
    for _ in range(nperm):
        if F(allv,rng.permutation(labs))>=obs-1e-12: cnt+=1
    return (cnt+1)/(nperm+1)

factors=[('Soil pH',0,phcol,['Acidic','Alkaline']),
         ('Soil organic matter',1,somcol,['Low','Medium']),
         ('Soil texture',2,texcol,['Loam','Silt Loam','Silty Clay Loam','Clay Loam'])]
metrics=[('Observed richness (features)',rich),('Shannon diversity (H\')',shan)]

fig,axes=plt.subplots(2,3,figsize=(12,8))
fig.suptitle('Alpha diversity across the 8 agroecological-zone soil metagenomes',fontsize=13,fontweight='bold')
rng=np.random.default_rng(7)
for ri,(mlabel,mdict) in enumerate(metrics):
    for (fname,fi,cmap,order) in factors:
        ax=axes[ri][fi]
        data=[]; present=[]
        for g in order:
            vals=[mdict[s] for s in samples if META[s][fi]==g]
            if vals: data.append(vals); present.append(g)
        bp=ax.boxplot(data,positions=range(len(present)),widths=0.55,patch_artist=True,
                      medianprops=dict(color='k'),showcaps=True)
        for patch,g in zip(bp['boxes'],present):
            patch.set_facecolor(cmap[g]); patch.set_alpha(0.45); patch.set_edgecolor('k')
        for i,g in enumerate(present):
            vals=[mdict[s] for s in samples if META[s][fi]==g]
            xj=i+rng.uniform(-0.13,0.13,len(vals))
            ax.scatter(xj,vals,s=42,color=cmap[g],edgecolors='k',linewidths=0.5,zorder=3)
        ax.set_xticks(range(len(present)))
        ax.set_xticklabels(['%s\n(n=%d)'%(g,sum(1 for s in samples if META[s][fi]==g)) for g in present],fontsize=8.5)
        if fi==0: ax.set_ylabel(mlabel,fontsize=9.5)
        if ri==0: ax.set_title(fname,fontsize=10.5,fontweight='bold')
        if len(present)==2:
            a=[mdict[s] for s in samples if META[s][fi]==present[0]]
            b=[mdict[s] for s in samples if META[s][fi]==present[1]]
            p=perm_p_2(a,b)
        else:
            grp=[[mdict[s] for s in samples if META[s][fi]==g] for g in present]
            p=perm_p_k(grp)
        y0,y1=ax.get_ylim(); ax.set_ylim(y0,y1+(y1-y0)*0.16)
        ax.text(0.5,0.94,'permutation P = %.3f'%p,transform=ax.transAxes,ha='center',fontsize=8.5)
        for sp in ('top','right'): ax.spines[sp].set_visible(False)

fig.tight_layout(rect=[0,0,1,0.95])
fig.savefig(os.path.join(SVG,'Fig1.svg'),bbox_inches='tight',facecolor='white')
fig.savefig(os.path.join(SVG,'Fig1.png'),dpi=300,bbox_inches='tight',facecolor='white')
print('Fig1 done')
