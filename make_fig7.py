#!/usr/bin/env python3
"""Figure 7 - ST1265 arose by a large chromosomal replacement from an ST35-like donor.
Single script, all four panels, page-fitting layout. Inputs:
  13_recomb_cc23/core.full.aln                     (panels A, B, D)
  13_recomb_cc23/gubbins.recombination_predictions.gff
  12_st1265/MLST_loci_vs_recombination.tsv
  08_tables/TableS6_donor_panel_scan.tsv           (panel C)
"""
import csv, os, re, pickle, itertools
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.linewidth':0.8,'pdf.fonttype':42})

P='.'; OUT=f'{P}/07_figures'; os.makedirs(OUT,exist_ok=True)
RED='#C0392B'; BLU='#2874A6'; YEL='#F7DC6F'; GRY='#D5D8DC'; PUR='#7D3C98'; GRN='#148F77'
REG=(443369,1197108); EXC=(3395000,3460000); WIN=5000
ST1265=['A53','ST1265_573.28585','ST1265_573.39654','ST1265_573.49605','ST1265_573.52633']
ST23  =['A11','A5','A9','A48','A933']

CACHE=f'{P}/13_recomb_cc23/aln_arrays_upper.pkl'
if os.path.exists(CACHE):
    seqs=pickle.load(open(CACHE,'rb'))
else:
    seqs={}; name=None; buf=[]
    for l in open(f'{P}/13_recomb_cc23/core.full.aln'):
        if l[0]=='>':
            if name: seqs[name]=np.frombuffer(''.join(buf).upper().encode(),dtype='S1')
            name=l[1:].strip(); buf=[]
        else: buf.append(l.strip())
    seqs[name]=np.frombuffer(''.join(buf).upper().encode(),dtype='S1')
    pickle.dump(seqs,open(CACHE,'wb'))
REF=seqs['Reference']; N=len(REF)
ACGT=np.isin(REF,[b'A',b'C',b'G',b'T'])

def density(names):
    """mean SNPs per kb vs the reference, in WIN-bp windows"""
    xs=[];ys=[]
    for s in range(0,N,WIN):
        e=min(s+WIN,N); ok=ACGT[s:e]
        if ok.sum()<WIN*0.5: continue
        tot=0
        for nm in names:
            q=seqs[nm][s:e]
            tot+=int(((q!=REF[s:e])&ok&np.isin(q,[b'A',b'C',b'G',b'T'])).sum())
        xs.append((s+WIN/2)/1e6); ys.append(tot/len(names)/ok.sum()*1000)
    return np.array(xs),np.array(ys)

fig=plt.figure(figsize=(7.2,8.6))
gs=fig.add_gridspec(3,2,height_ratios=[1.30,0.30,1.00],width_ratios=[1,1],
                    hspace=0.24,wspace=0.34,left=0.105,right=0.985,top=0.965,bottom=0.065)
gsA=gs[0,:].subgridspec(2,1,hspace=0.14)
axA1=fig.add_subplot(gsA[0]); axA2=fig.add_subplot(gsA[1],sharex=axA1,sharey=axA1)
axB=fig.add_subplot(gs[1,:],sharex=axA1)
axC=fig.add_subplot(gs[2,0]); axD=fig.add_subplot(gs[2,1])

# ---------------- A : SNP density along the chromosome ----------------
for ax,names,col,lab in ((axA1,ST1265,RED,'ST1265 group (n=5)'),
                         (axA2,ST23,BLU,'ST23 (n=5, this study)')):
    x,y=density(names)
    ax.axvspan(REG[0]/1e6,REG[1]/1e6,color=YEL,alpha=0.45,lw=0,zorder=0)
    ax.axvspan(EXC[0]/1e6,EXC[1]/1e6,color=GRY,alpha=0.75,lw=0,zorder=0)
    ax.plot(x,y,color=col,lw=0.7,zorder=3)
    ax.set_ylabel('SNPs per kb',fontsize=7.6)
    ax.text(0.985,0.86,lab,transform=ax.transAxes,ha='right',fontsize=8,color=col,fontweight='bold')
    ax.spines[['top','right']].set_visible(False)
    inr=(x*1e6>=REG[0])&(x*1e6<=REG[1]); out=(x*1e6<REG[0])|((x*1e6>REG[1])&((x*1e6<EXC[0])|(x*1e6>EXC[1])))
    ax.text(0.985,0.60,f'inside {y[inr].mean():.2f} / kb    outside {y[out].mean():.2f} / kb',
            transform=ax.transAxes,ha='right',fontsize=6.4,color='#566573')
axA1.tick_params(labelbottom=False)
axA1.set_ylim(0,None)
axA2.set_xlabel('Position on the NTUH-K2044 chromosome (Mb)',fontsize=7.6)
axA1.set_title('A',loc='left',fontweight='bold',fontsize=11,x=-0.072,y=1.02)
axA1.legend(handles=[Rectangle((0,0),1,1,fc=YEL,alpha=.45,lw=0),Rectangle((0,0),1,1,fc=GRY,alpha=.75,lw=0)],
            labels=[f'Replaced segment ({REG[0]//1000}-{REG[1]//1000} kb)','Divergent in both STs (reference)'],
            loc='upper left',bbox_to_anchor=(0.005,1.03),frameon=False,fontsize=6.3,handlelength=1.1,ncol=2)

# ---------------- B : recombination blocks and MLST loci ----------------
blocks=[]
for l in open(f'{P}/13_recomb_cc23/gubbins.recombination_predictions.gff'):
    if l.startswith('#'): continue
    f=l.split('\t')
    if len(f)>=9 and 'Node_9' in f[8]: blocks.append((int(f[3]),int(f[4])))
blocks.sort()
for a,b in blocks:
    axB.add_patch(Rectangle((a/1e6,0.52),(b-a)/1e6,0.34,fc=RED,ec='white',lw=0.4))
axB.text(blocks[0][0]/1e6,0.94,f'{len(blocks)} recombination blocks on the ST1265-group ancestral branch '
         f'({sum(b-a+1 for a,b in blocks)/1000:.0f} kb, r/m = 94.4)',fontsize=6.6,color=RED,va='bottom')
mlst=list(csv.DictReader(open(f'{P}/12_st1265/MLST_loci_vs_recombination.tsv'),delimiter='\t'))
loci=[]
for r in mlst:
    a_,b_=[int(v) for v in r['NTUH-K2044_AP006725_1based_inclusive'].split('-')]
    loci.append(((a_+b_)/2e6,r['locus'],r['ST1265_ancestor_Gubbins_recombination'].startswith('Yes')))
loci.sort()
prev=-9; lvl=0
for x,name,inside in loci:
    lvl = (lvl+1)%2 if (x-prev)<0.45 else 0     # stagger close neighbours
    prev=x
    c=PUR if inside else '#95A5A6'
    axB.plot([x],[0.40],marker='v',ms=5,color=c,clip_on=False)
    axB.text(x,0.22-0.26*lvl,f'$\\it{{{name}}}$',ha='center',va='top',fontsize=6.6,
             color=c,fontweight='bold' if inside else 'normal')
axB.set_ylim(-0.30,1.05); axB.axis('off')
axB.text(-0.072,0.98,'B',transform=axB.transAxes,fontweight='bold',fontsize=11,va='top')
axB.text(0.012,-0.02,'purple: the one MLST locus inside the replacement',transform=axB.transAxes,
         ha='left',va='top',fontsize=6.3,color=PUR)

# ---------------- C : donor panel scan ----------------
sc=[r for r in csv.DictReader(open(f'{P}/08_tables/TableS6_donor_panel_scan.tsv'),delimiter='\t')]
v=sorted(float(r['SNPs per kb']) for r in sc)
axC.scatter(range(1,len(v)+1),v,s=9,color='#95A5A6',edgecolor='none',zorder=3)
top=[(float(r['SNPs per kb']),r['ST']) for r in sc]
top.sort(); 
for rank,(val,st) in enumerate(top[:2],start=1):
    axC.scatter([rank],[val],s=34,color=GRN,edgecolor='white',lw=0.6,zorder=4)
    axC.annotate(f'{st}  ({val:.2f})',(rank,val),textcoords='offset points',
                 xytext=(14,10+10*(rank-1)),fontsize=7.2,color=GRN,fontweight='bold',
                 arrowprops=dict(arrowstyle='-',color=GRN,lw=0.6))
rest=[x for x in v if x>1]
axC.axhspan(min(rest),max(rest),color=GRY,alpha=0.45,lw=0,zorder=0)
axC.text(0.97,0.60,f'remaining {len(rest)} STs\n({min(rest):.2f}-{max(rest):.2f})',transform=axC.transAxes,
         ha='right',fontsize=6.6,color='#566573')
axC.set_yscale('log'); axC.set_ylim(0.05,14)
axC.set_xlabel('Reference panel genomes, ranked (150 distinct STs)',fontsize=7.4)
axC.set_ylabel('SNPs per kb vs the A53\nreplaced segment',fontsize=7.4,labelpad=2)
axC.set_title('C',loc='left',fontweight='bold',fontsize=11,x=-0.235,y=1.01)
axC.spines[['top','right']].set_visible(False)
axC.grid(axis='y',ls=':',lw=0.5,alpha=0.6); axC.set_axisbelow(True)

# ---------------- D : pairwise SNP density in three partitions ----------------
blkmask=np.zeros(N,bool)
for a,b in blocks: blkmask[a-1:b]=True
regmask=np.zeros(N,bool); regmask[REG[0]-1:REG[1]]=True
callable_=ACGT.copy()
for nm,arr in seqs.items(): callable_ &= np.isin(arr,[b'A',b'C',b'G',b'T'])
PARTS=[('Full aligned core',callable_),
       ('Within main region',callable_&regmask),
       ('Outside inferred blocks',callable_&~blkmask)]
ST23G=[n for n in seqs if n.startswith('A') and n!='A53']
def pdist(a,b,m):
    d=int(((seqs[a][m]!=seqs[b][m])).sum()); return d/m.sum()*1000
import random; random.seed(0)
for k,(lab,m) in enumerate(PARTS):
    w=[pdist(a,b,m) for a,b in itertools.combinations(ST23G,2)]
    x=[pdist('A53',b,m) for b in ST23G]
    for vals,off,col in ((w,-0.17,BLU),(x,0.17,RED)):
        axD.scatter([k+off+random.uniform(-0.055,0.055) for _ in vals],vals,s=11,color=col,
                    alpha=0.75,edgecolor='none',zorder=3)
        axD.plot([k+off-0.13,k+off+0.13],[np.median(vals)]*2,color=col,lw=1.6,zorder=4)
    axD.text(k+0.17,np.median(x)*1.35,f'{np.median(x):.3f}',ha='center',fontsize=6.6,color=RED)
axD.set_yscale('log'); axD.set_xticks(range(len(PARTS)))
axD.set_xticklabels([p[0].replace(' ','\n',1) for p in PARTS],fontsize=7.0)
axD.set_ylabel('Pairwise SNPs per kb of\nshared callable sites',fontsize=7.4)
axD.set_title('D',loc='left',fontweight='bold',fontsize=11,x=-0.195,y=1.01)
axD.spines[['top','right']].set_visible(False)
axD.grid(axis='y',ls=':',lw=0.5,alpha=0.6); axD.set_axisbelow(True)
axD.legend(handles=[plt.Line2D([],[],marker='o',ls='',ms=4,color=BLU,label=f'Within ST23 group (n={len(ST23G)*(len(ST23G)-1)//2})'),
                    plt.Line2D([],[],marker='o',ls='',ms=4,color=RED,label=f'A53 vs ST23 group (n={len(ST23G)})')],
           loc='center left',bbox_to_anchor=(0.0,0.47),frameon=False,fontsize=6.4,handletextpad=0.3)

for ext in ('pdf','png'):
    fig.savefig(f'{OUT}/Figure7_ST1265_replacement.{ext}',dpi=400)
import re as _re
print('Figure7 rebuilt (single script)')
print(f'  blocks {len(blocks)}, {sum(b-a+1 for a,b in blocks):,} bp')
print(f'  callable sites {callable_.sum():,} / {N:,}')
for lab,m in PARTS:
    w=[pdist(a,b,m) for a,b in itertools.combinations(ST23G,2)]
    x=[pdist('A53',b,m) for b in ST23G]
    print(f'  {lab:26} within-ST23 median {np.median(w):.3f}  A53-vs-ST23 median {np.median(x):.3f}')
