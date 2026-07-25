#!/usr/bin/env python3
"""Fig. S3 - Quality of ARG detections (CARD/RGI on assembled contigs).
(A) distribution of best-hit percent identity of predicted ORFs to CARD reference proteins
(B) percent identity vs reference coverage, coloured by drug class
Reads Data S3.xlsx (sheet 'All ORF hits'). Outputs ../plots/FigS3.svg (+ png)."""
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

rows=read_sheet('Data S3','All ORF hits')
hdr=[str(h) for h in rows[0]]
def col(*cands):
    for c in cands:
        if c in hdr: return hdr.index(c)
    for i,h in enumerate(hdr):
        for c in cands:
            if c.lower() in h.lower(): return i
    return None
ci_id=col('Best_Identities','Best_Identity','Identity','Pct_identity')
ci_cov=col('Pct_length_ref','Percentage_length_reference','Coverage','Pct_coverage')
ci_dc=col('DrugClass','Primary_drug_cla','Drug Class','Drug_class')
data=[]
for r in rows[1:]:
    try: idv=float(r[ci_id])
    except (TypeError,ValueError): continue
    try: cov=float(r[ci_cov]) if ci_cov is not None else np.nan
    except (TypeError,ValueError): cov=np.nan
    dc=str(r[ci_dc]).split(';')[0].strip() if ci_dc is not None and r[ci_dc] is not None else 'Unknown'
    data.append((idv,cov,dc))
ident=np.array([d[0] for d in data]); cov=np.array([d[1] for d in data]); dclass=[d[2] for d in data]

fig,(ax,ax2)=plt.subplots(1,2,figsize=(12,5.2))
fig.suptitle('Quality of ARG detections (CARD/RGI on assembled contigs)',fontsize=13,fontweight='bold')
ax.hist(ident,bins=np.arange(min(30,ident.min()-2),101,5),color='#4C72B0',edgecolor='k',linewidth=0.5)
ax.axvline(40,color='#D55E00',ls='--',lw=1.3,label='40% identity'); ax.axvline(70,color='#009E73',ls='--',lw=1.3,label='70% identity')
ax.set_xlabel('Best-hit percent identity to CARD reference (%)'); ax.set_ylabel('Number of ORF hits')
ax.legend(frameon=False,fontsize=8.5); ax.set_title('A',fontsize=11,fontweight='bold',loc='left')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

cls=sorted(set(dclass),key=lambda c:-dclass.count(c))
topc=cls[:8]; palette=plt.cm.tab10(np.linspace(0,1,len(topc)))
cmap={c:palette[i] for i,c in enumerate(topc)}
for i in range(len(ident)):
    c=dclass[i]; col_=cmap.get(c,'0.7')
    ax2.scatter(ident[i],cov[i] if not np.isnan(cov[i]) else 0,s=34,color=col_,edgecolors='k',linewidths=0.3,alpha=0.85)
from matplotlib.lines import Line2D
handles=[Line2D([0],[0],marker='o',color='w',markerfacecolor=cmap[c],markeredgecolor='k',markersize=8,label=c) for c in topc]
ax2.legend(handles=handles,frameon=False,fontsize=7.5,loc='lower right',title='Drug class',title_fontsize=8)
ax2.set_xlabel('Best-hit percent identity (%)'); ax2.set_ylabel('Reference coverage (%)')
ax2.set_title('B',fontsize=11,fontweight='bold',loc='left')
for sp in ('top','right'): ax2.spines[sp].set_visible(False)
fig.tight_layout(rect=[0,0,1,0.94])
fig.savefig(os.path.join(SVG,'FigS3.svg'),bbox_inches='tight',facecolor='white')
fig.savefig(os.path.join(SVG,'FigS3.png'),dpi=300,bbox_inches='tight',facecolor='white')
print('FigS3 done')
