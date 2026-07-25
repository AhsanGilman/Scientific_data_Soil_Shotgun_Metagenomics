#!/usr/bin/env python3
"""Fig. 4 - Does soil pH shape the bacterial domain?
(A) bacterial relative abundance by pH class
(B) leading bacterial phyla by pH class (8 phyla)   -- Data S1 - Bacteria phylum section
(C) bacterial-community Aitchison PCoA coloured by pH -- Data S2 - PCoA_coordinates
(D) within- vs between-pH community distance         -- distances in PCoA space + Mantel
Outputs ../plots/Fig4.svg (+ png).

NOTE: Panel A shows the per-pH-class GROUP MEAN (the only bacterial-abundance summary present
in the shared files). The original boxplot with per-sample points needs the per-sample table."""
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
def s2(n): return read_sheet('Data S2',n)

dom=s2('Domain_abundance_by_pH')[1:]
bac=[r for r in dom if r[0]=='Bacteria'][0]
bac_ac,bac_al=float(bac[1]),float(bac[2])

rows=read_sheet('Data S1','Bacteria')
acid={}; alk={}
for r in rows[2:]:
    if r[0] is None or str(r[0]).startswith('====='): break
    na,va=r[3],r[4]; nb,vb=r[6],r[7]
    try:
        if na and str(na).lower() not in ('unclassified','none'): acid[str(na).strip()]=float(va)
    except (TypeError,ValueError): pass
    try:
        if nb and str(nb).lower() not in ('unclassified','none'): alk[str(nb).strip()]=float(vb)
    except (TypeError,ValueError): pass
topph=[k for k,_ in sorted(acid.items(),key=lambda x:-x[1])[:8]]

coord=s2('PCoA_coordinates')[1:]
samples=[r[0] for r in coord]; ph=[r[1] for r in coord]
x=np.array([float(r[4]) for r in coord]); y=np.array([float(r[5]) for r in coord])
DM=s2('Domain_Mantel_pH')[1:]
man=[r for r in DM if r[0]=='Bacteria'][0]
man_r,man_p=float(man[2]),float(man[3])

pal={'Acidic':'#E69F00','Alkaline':'#0072B2'}
fig,axes=plt.subplots(2,2,figsize=(11,9.5))
fig.suptitle('H2 (Bacteria): does soil pH shape the bacterial domain?',fontsize=13,fontweight='bold')

# A group-mean bacterial abundance
ax=axes[0,0]
ax.bar(['Acidic\n(n=6)','Alkaline\n(n=2)'],[bac_ac,bac_al],
       color=[pal['Acidic'],pal['Alkaline']],edgecolor='k',linewidth=0.6,width=0.6)
for i,v in enumerate([bac_ac,bac_al]): ax.text(i,v+0.04,'%.2f'%v,ha='center',fontsize=9)
ax.set_ylim(97.3,99.7); ax.set_ylabel('Bacteria (% of classified reads)')
ax.annotate('# P = 0.857',xy=(0.5,99.4),ha='center',fontsize=9)
ax.plot([0,0,1,1],[99.2,99.3,99.3,99.2],color='k',lw=0.9)
ax.set_title('A  Bacterial relative abundance by pH (group mean)',fontsize=10,fontweight='bold',loc='left')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

# B leading 8 phyla
ax=axes[0,1]
yv=np.arange(len(topph)); w=0.4
ax.barh(yv-w/2,[acid[p] for p in topph],w,color=pal['Acidic'],edgecolor='k',linewidth=0.5,label='Acidic')
ax.barh(yv+w/2,[alk.get(p,0) for p in topph],w,color=pal['Alkaline'],edgecolor='k',linewidth=0.5,label='Alkaline')
ax.set_yticks(yv); ax.set_yticklabels(topph,fontsize=9); ax.invert_yaxis()
ax.set_xlabel('Mean relative abundance within Bacteria (%)'); ax.legend(frameon=False,fontsize=8.5)
ax.set_title('B  Top bacterial phyla by pH',fontsize=10,fontweight='bold',loc='left')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

# C PCoA by pH
ax=axes[1,0]
for g,c in pal.items():
    idx=[i for i,val in enumerate(ph) if val==g]
    if idx: ax.scatter(x[idx],y[idx],s=120,c=c,edgecolors='k',linewidths=0.6,label=g,zorder=3)
for i,s in enumerate(samples): ax.annotate(s,(x[i],y[i]),fontsize=6.5,xytext=(4,3),textcoords='offset points',color='0.35')
ax.axhline(0,color='0.85',lw=0.8); ax.axvline(0,color='0.85',lw=0.8)
ax.set_xlabel('PCoA1 (23.4%)'); ax.set_ylabel('PCoA2 (19.1%)'); ax.legend(frameon=False,fontsize=8.5)
ax.set_title('C  Bacterial community (Aitchison PCoA)\nPERMANOVA by pH: R$^2$=0.13, P=0.680',
             fontsize=10,fontweight='bold',loc='left')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

# D within/between pH pairwise distance
ax=axes[1,1]
n=len(samples); same=[]; diff=[]
for i in range(n):
    for j in range(i+1,n):
        d=np.hypot(x[i]-x[j],y[i]-y[j])
        (same if ph[i]==ph[j] else diff).append(d)
bp=ax.boxplot([same,diff],tick_labels=['Within same pH','Between pH'],patch_artist=True,widths=0.5)
for patch in bp['boxes']: patch.set_facecolor('0.85')
for arr,xx in [(same,1),(diff,2)]:
    ax.scatter(np.random.uniform(xx-0.08,xx+0.08,len(arr)),arr,s=22,c='#0072B2',edgecolors='k',linewidths=0.3,zorder=3)
ax.set_ylabel('Pairwise Aitchison distance (PCoA space)')
ax.text(0.5,0.97,'Mantel r = %.2f, P = %.3f'%(man_r,man_p),transform=ax.transAxes,ha='center',va='top',fontsize=9)
ax.set_title('D  Community distance vs pH separation',fontsize=10,fontweight='bold',loc='left')
for sp in ('top','right'): ax.spines[sp].set_visible(False)

fig.tight_layout(rect=[0,0,1,0.95])
fig.savefig(os.path.join(SVG,'Fig4.svg'),bbox_inches='tight',facecolor='white')
fig.savefig(os.path.join(SVG,'Fig4.png'),dpi=300,bbox_inches='tight',facecolor='white')
print('Fig4 done')
