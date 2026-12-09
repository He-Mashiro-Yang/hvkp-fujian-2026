#!/usr/bin/env python3
"""Figure 8 - ST1265 arose by a large chromosomal replacement from an ST35-like donor."""
import pickle, csv, re, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.gridspec import GridSpec
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.linewidth':0.8,'pdf.fonttype':42})

RED='#C0392B'; BLU='#2874A6'; YEL='#F4D03F'; GRY='#D5D8DC'; PUR='#7D3C98'; GRN='#148F77'
REG=(443369,1197108); PHO=(1105573,1105993); EXC=(3395000,3460000)
d=pickle.load(open('/tmp/prof.pkl','rb')); B=5000
ST1265=['A53','573.28585','573.39654','573.52633','573.49605']
ST23=['A11','A5','A9','A48','A933']
def prof(nm):
    m,c=d[nm]; xs=[];ys=[]
    for s in range(0,len(m),B):
        cc=sum(c[s:s+B])
        if cc>=B*0.5: xs.append((s+B/2)/1e6); ys.append(sum(m[s:s+B])/cc*1000)
    return xs,ys

fig=plt.figure(figsize=(7.2,8.2))
gs=GridSpec(4,1,height_ratios=[1.0,1.0,0.52,0.95],hspace=0.55,
            left=0.085,right=0.98,top=0.975,bottom=0.062)

# ---- A: SNP density ----
axA=fig.add_subplot(gs[0]); axB=fig.add_subplot(gs[1],sharex=axA)
for ax,grp,col,lab in ((axA,ST1265,RED,'ST1265 (n=5, incl. A53)'),(axB,ST23,BLU,'ST23 (n=5, this study)')):
    ax.add_patch(Rectangle((REG[0]/1e6,0),(REG[1]-REG[0])/1e6,100,fc=YEL,alpha=0.28,ec='none',zorder=0))
    ax.add_patch(Rectangle((EXC[0]/1e6,0),(EXC[1]-EXC[0])/1e6,100,fc=GRY,alpha=0.55,ec='none',zorder=0))
    for nm in grp:
        xs,ys=prof(nm); ax.plot(xs,ys,lw=0.55,color=col,alpha=1.0 if nm=='A53' else 0.65)
    ax.axvline(PHO[0]/1e6,color=PUR,lw=0.8,ls='--',zorder=5)
    ax.set_ylim(0,45); ax.set_ylabel('SNPs per kb',fontsize=7.5)
    ax.text(1.30,36,lab,fontsize=8,fontweight='bold',color=col,va='center')
    for s in ('top','right'): ax.spines[s].set_visible(False)
axA.text(PHO[0]/1e6+0.05,24,'phoE',fontsize=7,color=PUR,style='italic')
axA.text(-0.072,1.02,'A',transform=axA.transAxes,fontsize=12,fontweight='bold',va='bottom')
axA.set_xlim(0,5.25); plt.setp(axA.get_xticklabels(),visible=False)
axB.set_xlabel('Position on the NTUH-K2044 chromosome (Mb)',fontsize=7.5)
axA.legend(handles=[Rectangle((0,0),1,1,fc=YEL,alpha=.28,ec='none',label='Replaced segment (443-1,197 kb)'),
                    Rectangle((0,0),1,1,fc=GRY,alpha=.55,ec='none',label='Divergent in both STs (reference)')],
           loc='upper right',bbox_to_anchor=(1.0,1.03),frameon=False,fontsize=6.3,
           handlelength=1.4,handletextpad=0.4,labelspacing=0.28)

# ---- B: Gubbins blocks + MLST loci ----
axC=fig.add_subplot(gs[2],sharex=axA)
blocks=[]
for ln in open('13_recomb_cc23/gubbins.recombination_predictions.gff'):
    if ln.startswith('#'): continue
    p=ln.rstrip().split('\t')
    if len(p)<9: continue
    m=re.search(r'taxa="([^"]*)"',p[8]); t=(m.group(1).strip() if m else '')
    if len(t.split())==5 and 'A53' in t: blocks.append((int(p[3]),int(p[4])))
for s,e in blocks:
    axC.add_patch(Rectangle((s/1e6,0.58),(e-s)/1e6,0.26,fc=RED,ec='none'))
axC.text(0.0,0.96,'Recombination blocks on the ST1265 ancestral branch',
         fontsize=6.6,va='center',ha='left',color=RED)
LOCI={'rpoB':228903,'pgi':282482,'phoE':1105573,'gapA':2140937,'tonB':3122748,'infB':4654388,'mdh':4720390}
order=sorted(LOCI.items(),key=lambda kv:kv[1])
lastx=-9; row=0
for nm,p in order:
    inside=REG[0]<=p<=REG[1]
    row = (row+1)%2 if (p-lastx)/1e6 < 0.42 else 0
    lastx=p
    axC.plot([p/1e6],[0.30],'v',ms=5,mfc=PUR if inside else '#95A5A6',mec='white',mew=0.5)
    y=0.14 if row==0 else 0.00
    axC.plot([p/1e6,p/1e6],[0.27,y+0.09],color='#AEB6BF',lw=0.5,zorder=1)
    axC.text(p/1e6,y,nm,fontsize=6,ha='center',va='bottom',style='italic',
             color=PUR if inside else '#566573',fontweight='bold' if inside else 'normal')
axC.set_ylim(0,1); axC.axis('off')
axC.text(-0.072,1.0,'B',transform=axC.transAxes,fontsize=12,fontweight='bold',va='bottom')
axC.text(0.0,0.42,'MLST loci',fontsize=6.6,va='center',ha='left',color='#566573')

# ---- C: donor scan ----
axD=fig.add_subplot(gs[3])
rows=list(csv.DictReader(open('08_tables/TableS6_donor_panel_scan.tsv'),delimiter='\t'))
vals=[float(r['SNPs per kb']) for r in rows]
axD.plot(range(1,len(vals)+1),vals,'o',ms=2.6,mfc='#95A5A6',mec='none')
for i,(r,ty) in enumerate(zip(rows[:2],(3.2,1.3)),1):
    axD.plot([i],[float(r['SNPs per kb'])],'o',ms=6,mfc=GRN,mec='white',mew=0.6,zorder=5)
    axD.annotate(f"{r['ST']}  ({float(r['SNPs per kb']):.2f})",xy=(i,float(r['SNPs per kb'])),
                 xytext=(i+12,ty),fontsize=7.2,color=GRN,fontweight='bold',va='center',
                 arrowprops=dict(arrowstyle='-',color=GRN,lw=0.7))
axD.axhspan(6.0,8.6,fc=GRY,alpha=0.35,ec='none',zorder=0)
axD.text(len(vals)*0.99,4.7,'remaining 148 STs (6.02-8.46)',fontsize=6.9,ha='right',va='center',color='#566573')
axD.set_xlabel('Reference panel genomes, ranked (150 complete genomes, 150 distinct STs)',fontsize=7.5)
axD.set_ylabel('SNPs per kb vs the\nA53 replaced segment',fontsize=7.5)
axD.set_ylim(-0.6,9.4); axD.set_xlim(-4,len(vals)+5)
for s in ('top','right'): axD.spines[s].set_visible(False)
axD.text(-0.072,1.02,'C',transform=axD.transAxes,fontsize=12,fontweight='bold',va='bottom')

fig.savefig('07_figures/Figure8_ST1265_replacement.pdf')
fig.savefig('07_figures/Figure8_ST1265_replacement.png',dpi=400)
print('OK  blocks:',len(blocks))
