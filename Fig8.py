#!/usr/bin/env python3
"""Fig. 8 - KEGG functional pathway profiles across the eight agro-ecological hotspots.
Bubble plot of the 30 most abundant KEGG pathways. Reads Data S4.xlsx (sheet 'KEGG pathway abundance'); sample metadata
from Data S5.xlsx (sheet 'Metadata'). Outputs ../plots/Fig8.svg (+ png)."""
import os, csv, pandas as pd, numpy as np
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

df=pd.read_excel(os.path.join(FILES,'Data S4.xlsx'),sheet_name='KEGG pathway abundance').set_index('Pathway_Name')

# sample metadata from Data S5.xlsx (sheet 'Metadata')
META={}
for r in read_sheet('Data S5','Metadata')[1:]: META[str(r[0])]=(r[1],r[2],r[3])
ph={s:v[0] for s,v in META.items()}
som={s:v[1] for s,v in META.items()}
tex={s:v[2] for s,v in META.items()}
col_labels=['AEZ-2','AEZ-18','AEZ-20','AEZ-23','AEZ-26','AEZ-29','AEZ-11','AEZ-13']
df=df[col_labels]
drop=['Metabolic pathways','Biosynthesis of secondary metabolites',
      'Microbial metabolism in diverse environments','Biosynthesis of amino acids',
      'Carbon metabolism','Biosynthesis of cofactors','Degradation of aromatic compounds',
      '2-Oxocarboxylic acid metabolism','Fatty acid metabolism','Nucleotide metabolism',
      'Biosynthesis of nucleotide sugars']
df=df[~df.index.to_series().apply(lambda x: any(k.lower()==x.strip().lower() for k in drop))]
pct=df.divide(df.sum(axis=0),axis=1)*100.0
top=pct.loc[pct.mean(axis=1).sort_values(ascending=False).index[:30]]
log=np.log10(top+1e-6)
zz=log.sub(log.mean(axis=1),axis=0).div(log.std(axis=1).replace(0,np.nan),axis=0)
def tidy(s): s=s.strip(); return s if len(s)<=44 else s[:41]+'...'
row_labels=[tidy(i) for i in top.index]; n_rows,n_cols=top.shape
xs,ys,sizes,colors=[],[],[],[]; SCALE=26.0
for ri,path in enumerate(top.index):
    for ci,s in enumerate(col_labels):
        xs.append(ci); ys.append(ri); sizes.append(max(top.loc[path,s]*SCALE,2)); colors.append(zz.loc[path,s])
pal_ph={'Acidic':'#E69F00','Alkaline':'#0072B2'}
pal_som={'Low':'#D55E00','Medium':'#009E73'}
pal_tex={'Loam':'#56B4E9','Silt Loam':'#CC79A7','Silty Clay Loam':'#F0E442','Clay Loam':'#999999'}
fig=plt.figure(figsize=(12,12.5))
gs=gridspec.GridSpec(4,2,height_ratios=[0.32,0.32,0.32,20],width_ratios=[30,11],hspace=0.05,wspace=0.04)
ax_ph=fig.add_subplot(gs[0,0]); ax_som=fig.add_subplot(gs[1,0]); ax_tex=fig.add_subplot(gs[2,0])
ax=fig.add_subplot(gs[3,0]); ax_leg=fig.add_subplot(gs[3,1]); ax_leg.axis('off')
XLIM=(-0.6,n_cols-0.4)
def annot(axx,mapping,pal,label):
    for xi,s in enumerate(col_labels): axx.add_patch(plt.Rectangle((xi-0.5,0),1,1,color=pal[mapping[s]]))
    axx.set_xlim(*XLIM); axx.set_ylim(0,1); axx.set_xticks([]); axx.set_yticks([0.5]); axx.set_yticklabels([label],fontsize=9)
    for sp in axx.spines.values(): sp.set_visible(False)
    axx.tick_params(length=0)
annot(ax_ph,ph,pal_ph,'Soil pH'); annot(ax_som,som,pal_som,'Organic matter'); annot(ax_tex,tex,pal_tex,'Texture')
ax_ph.set_title('KEGG functional pathway profiles across eight agro-ecological hotspots',fontsize=12,fontweight='bold',pad=10)
for axx in (ax_ph,ax_som,ax_tex): axx.axvline(5.5,color='0.25',lw=1.0,ls='--')
sc=ax.scatter(xs,ys,s=sizes,c=colors,cmap='RdBu_r',vmin=-2,vmax=2,edgecolors='0.35',linewidths=0.4,alpha=0.95)
ax.set_xlim(*XLIM); ax.set_ylim(-0.6,n_rows-0.4); ax.invert_yaxis()
ax.set_xticks(range(n_cols)); ax.set_xticklabels(col_labels,rotation=45,ha='right',fontsize=9)
ax.set_yticks(range(n_rows)); ax.set_yticklabels(row_labels,fontsize=8)
ax.set_axisbelow(True); ax.grid(True,color='0.9',lw=0.5); ax.axvline(5.5,color='0.25',lw=1.0,ls='--')
ax.text(2.5,-1.1,'Acidic',ha='center',fontsize=9,fontweight='bold'); ax.text(6.5,-1.1,'Alkaline',ha='center',fontsize=9,fontweight='bold')
for sp in ('top','right'): ax.spines[sp].set_visible(False)
cax=ax_leg.inset_axes([0.12,0.72,0.14,0.26]); cb=fig.colorbar(sc,cax=cax)
cb.set_label('Row z-score\n(log10 rel. abundance)',fontsize=9); cb.ax.tick_params(labelsize=8)
size_refs=[1,5,10,20]
sh=[ax.scatter([],[],s=v*SCALE,facecolor='0.6',edgecolor='0.3',linewidth=0.4,label=f'{v}%') for v in size_refs]
l_size=ax_leg.legend(handles=sh,title='Relative abundance',loc='upper left',bbox_to_anchor=(0.0,0.66),
                     frameon=False,labelspacing=1.7,borderpad=1.0,handletextpad=1.2,fontsize=9.5,title_fontsize=10.5)
l_size.get_title().set_fontweight('bold'); ax_leg.add_artist(l_size)
def mkleg(pal,title,y):
    h=[Patch(facecolor=v,edgecolor='0.3',linewidth=0.4,label=k) for k,v in pal.items()]
    l=ax_leg.legend(handles=h,title=title,loc='upper left',bbox_to_anchor=(0.0,y),frameon=False,fontsize=9.5,
                    title_fontsize=10.5,handlelength=1.2,handleheight=1.2,labelspacing=0.35,borderpad=0.2)
    l.get_title().set_fontweight('bold'); ax_leg.add_artist(l)
mkleg(pal_ph,'Soil pH',0.34); mkleg(pal_som,'Soil organic matter',0.22); mkleg(pal_tex,'Soil texture',0.10)
fig.savefig(os.path.join(SVG,'Fig8.svg'),bbox_inches='tight',facecolor='white')
fig.savefig(os.path.join(SVG,'Fig8.png'),dpi=300,bbox_inches='tight',facecolor='white')
print('Fig8 done')
