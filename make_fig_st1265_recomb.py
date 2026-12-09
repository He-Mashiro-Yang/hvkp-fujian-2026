#!/usr/bin/env python3
"""ST1265 vs ST23: chromosomal SNP-density profile against NTUH-K2044."""
import pickle, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.linewidth':0.8,'pdf.fonttype':42})
d=pickle.load(open('/tmp/prof.pkl','rb'))
B=5000; PHO=1105573
ST1265=['A53','573.28585','573.39654','573.52633','573.49605']
ST23=['A11','A5','A9','A48','A933']
def prof(nm):
    m,c=d[nm]; xs=[];ys=[]
    for s in range(0,len(m),B):
        cc=sum(c[s:s+B])
        if cc>=B*0.5:
            xs.append((s+B/2)/1e6); ys.append(sum(m[s:s+B])/cc*1000)
    return xs,ys
BLK=[(440000,1185000,'phoE')]
fig,axes=plt.subplots(2,1,figsize=(7.2,4.4),sharex=True,
                      gridspec_kw={'hspace':0.18,'left':0.085,'right':0.985,'top':0.93,'bottom':0.115})
for ax,grp,col,lab in ((axes[0],ST1265,'#C0392B','ST1265 (n=5, incl. A53)'),
                       (axes[1],ST23,'#2874A6','ST23 (n=5, this study)')):
    for a,b,_ in BLK:
        ax.add_patch(Rectangle((a/1e6,0),(b-a)/1e6,100,fc='#F4D03F',alpha=0.28,ec='none',zorder=0))
    ax.add_patch(Rectangle((3.395,0),0.065,100,fc='#D5D8DC',alpha=0.55,ec='none',zorder=0))
    for nm in grp:
        xs,ys=prof(nm)
        ax.plot(xs,ys,lw=0.55,color=col,alpha=0.65 if nm!='A53' else 1.0,
                zorder=4 if nm=='A53' else 3)
    ax.axvline(PHO/1e6,color='#7D3C98',lw=0.8,ls='--',zorder=5)
    ax.set_ylim(0,45); ax.set_ylabel('SNPs per kb',fontsize=8)
    ax.text(1.30,36.5,lab,fontsize=8.5,fontweight='bold',color=col,va='center',ha='left')
    for s in ('top','right'): ax.spines[s].set_visible(False)
axes[1].set_xlabel('Position on the NTUH-K2044 chromosome (Mb)',fontsize=8)
axes[0].set_xlim(0,5.25)
axes[0].text(PHO/1e6+0.04, 25, 'phoE', fontsize=7.5, color='#7D3C98',
             ha='left', va='center', style='italic')
axes[0].legend(handles=[Rectangle((0,0),1,1,fc='#F4D03F',alpha=0.28,ec='none',label='ST1265-specific segment (443-1,197 kb)'),
                        Rectangle((0,0),1,1,fc='#D5D8DC',alpha=0.55,ec='none',label='Divergent in both STs (reference)'),
                        Line2D([],[],color='#7D3C98',ls='--',lw=0.8,label='phoE (MLST locus)')],
               loc='upper right',bbox_to_anchor=(1.0,1.0),frameon=False,fontsize=6.2,
               handlelength=1.4,handletextpad=0.4,labelspacing=0.3)
os.makedirs('07_figures',exist_ok=True)
fig.savefig('07_figures/FigureS_ST1265_recombination.pdf')
fig.savefig('07_figures/FigureS_ST1265_recombination.png',dpi=400)
print('OK')
