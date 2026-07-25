#!/usr/bin/env python3
"""Fig. 6 - A shared core microbiome across the 8 agroecological hubs.
All panels computed directly from the per-sample taxonomic feature table (Data S6.xlsx (sheet 'Feature table')).
(A) feature prevalence distribution, stacked by domain (core >= 6/8)
(B) core membership per domain (% with n/N)
(C) community share captured by the core, per sample (bars coloured by pH)
(D) occupancy-abundance relationship of ALL features (prevalence vs mean rel. abundance)
Sample pH from Data S5.xlsx (sheet 'Metadata'). Outputs ../plots/Fig6.svg (+ png)."""
import os, csv, numpy as np, pandas as pd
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

_df=pd.read_excel(os.path.join(FILES,'Data S6.xlsx'),sheet_name='Feature table',index_col=0)
_tc=['Kingdom','Phylum','Class','Order','Family','Genus','Species','Lineage']
tax=_df[_tc].rename(columns=str.lower)
otu=_df.drop(columns=_tc)
dom=tax['kingdom'].map(lambda k:'Viruses' if str(k).startswith('Vir') else k)
ORDER=['AEZ-2','AEZ-11','AEZ-13','AEZ-18','AEZ-20','AEZ-23','AEZ-26','AEZ-29']
otu=otu[ORDER]
PH={}
for r in read_sheet('Data S5','Metadata')[1:]: PH[str(r[0])]=r[1]
pcol={'Acidic':'#E69F00','Alkaline':'#0072B2'}
domcol={'Bacteria':'#4C72B0','Archaea':'#DD8452','Fungi':'#55A868','Viruses':'#8172B2'}
doms=['Bacteria','Archaea','Fungi','Viruses']

prev=(otu>0).sum(axis=1).values
tot=otu.sum(axis=0)
rel=otu.divide(tot,axis=1)*100
mean_rel=rel.mean(axis=1).values
CORE_K=6

fig,axes=plt.subplots(2,2,figsize=(11,9.5))
fig.suptitle('A shared core microbiome across the 8 agroecological hubs',fontsize=13,fontweight='bold')

ax=axes[0,0]; ks=np.arange(1,9); bottom=np.zeros(8)
for d in doms:
    counts=[int(np.sum((prev==k)&(dom.values==d))) for k in ks]
    ax.bar(ks,counts,bottom=bottom,color=domcol[d],edgecolor='k',linewidth=0.3,label=d)
    bottom+=np.array(counts)
ax.axvline(5.5,color='k',ls='--',lw=1.1); ax.text(5.6,bottom.max()*0.9,'core >=6/8',fontsize=8.5)
ax.set_xlabel('Prevalence (number of samples present)'); ax.set_ylabel('Number of features')
ax.legend(frameon=False,fontsize=8.5,ncol=4,loc='upper center',bbox_to_anchor=(0.5,1.13))
ax.set_title('A  Feature prevalence distribution',fontsize=10,fontweight='bold',loc='left')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

ax=axes[0,1]
totd=[int(np.sum(dom.values==d)) for d in doms]
cord=[int(np.sum((prev>=CORE_K)&(dom.values==d))) for d in doms]
pct=[100*c/t if t else 0 for c,t in zip(cord,totd)]
ax.bar(doms,pct,color=[domcol[d] for d in doms],edgecolor='k',linewidth=0.6)
for i,(p,c,t) in enumerate(zip(pct,cord,totd)):
    ax.text(i,p+1.5,'%.0f%%\n(%d/%d)'%(p,c,t),ha='center',fontsize=8.5)
ax.set_ylabel('Core features (% of domain, >=6/8)'); ax.set_ylim(0,112)
ax.set_title('B  Core membership by domain',fontsize=10,fontweight='bold',loc='left')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

ax=axes[1,0]
core_mask=prev>=CORE_K
core_share=(otu[core_mask].sum(axis=0)/tot*100).reindex(ORDER)
ax.bar(range(8),core_share.values,color=[pcol[PH[s]] for s in ORDER],edgecolor='k',linewidth=0.6)
for i,v in enumerate(core_share.values): ax.text(i,v+0.05,'%.1f'%v,ha='center',fontsize=8)
lo=max(0,core_share.min()-2); ax.set_ylim(lo,100.5)
ax.set_ylabel('Reads from core features (% per sample)')
ax.set_xticks(range(8)); ax.set_xticklabels(ORDER,rotation=45,ha='right',fontsize=8.5)
for t,s in zip(ax.get_xticklabels(),ORDER): t.set_color(pcol[PH[s]])
ax.legend(handles=[Patch(fc=pcol['Acidic'],label='Acidic'),Patch(fc=pcol['Alkaline'],label='Alkaline')],
          frameon=False,fontsize=8.5,ncol=2,loc='upper right')
ax.set_title('C  Community share captured by the core',fontsize=10,fontweight='bold',loc='left')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

ax=axes[1,1]; rng=np.random.default_rng(3)
for d in doms:
    m=(dom.values==d)&(mean_rel>0)
    xj=prev[m]+rng.uniform(-0.16,0.16,int(m.sum()))
    ax.scatter(xj,mean_rel[m],s=10,color=domcol[d],alpha=0.45,edgecolors='none',label=d)
ax.set_yscale('log'); ax.set_xlim(0.5,8.5); ax.set_xticks(range(1,9))
ax.axvline(5.5,color='k',ls='--',lw=1.0)
ax.set_xlabel('Prevalence (number of samples present)'); ax.set_ylabel('Mean relative abundance (%, log)')
ax.legend(frameon=False,fontsize=8,ncol=4,loc='lower right',markerscale=2)
ax.set_title('D  Occupancy-abundance relationship (all features)',fontsize=10,fontweight='bold',loc='left')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

fig.tight_layout(rect=[0,0,1,0.95])
fig.savefig(os.path.join(SVG,'Fig6.svg'),bbox_inches='tight',facecolor='white')
fig.savefig(os.path.join(SVG,'Fig6.png'),dpi=300,bbox_inches='tight',facecolor='white')
print('Fig6 done  (core Bacteria %d/%d)'%(cord[0],totd[0]))
