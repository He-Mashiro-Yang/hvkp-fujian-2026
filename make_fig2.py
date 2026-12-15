#!/usr/bin/env python3
"""Figure 2 - core-genome phylogeny with genotype annotation tracks (37 isolates)."""
import csv, re, os, sys, collections
sys.path.insert(0,os.path.join(os.path.dirname(__file__)))
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle
from matplotlib.lines import Line2D
from matplotlib.gridspec import GridSpec
from treeutil import parse, midpoint_root, layout

P='.'; OUT=os.path.join(P,'07_figures'); os.makedirs(OUT,exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.linewidth':0.8,'pdf.fonttype':42})

# ---------- data ----------
kl={r['strain']:r for r in csv.DictReader(open(f'{P}/02_typing/kleborate_key_columns.tsv'),delimiter='\t')}
S=lambda f: re.sub(r'\.fasta$','',f.split('/')[-1])
def load(fn):
    d=collections.defaultdict(set)
    for r in csv.DictReader(open(f'{P}/02_typing/{fn}'),delimiter='\t'): d[S(r['#FILE'])].add(r['GENE'])
    return d
vf=load('vfdb.tsv'); pl=load('plasmidfinder.tsv'); rf=load('resfinder.tsv')
INTR=re.compile(r'^(OqxA|OqxB|fosA|blaSHV|blaOKP)')

root=midpoint_root(parse(open(f'{P}/04_tree_37/crkp37_ufboot.treefile').read()))
pos,tips=layout(root); order=[t.name for t in tips]; n=len(order)

GREY='#BFC9CA'
PST={'ST23':'#C0392B','ST29':'#2874A6','ST65':'#239B56','ST592':'#B9770E','ST37':'#7D3C98'}
PKL={'KL1':'#C0392B','KL2':'#2874A6','KL57':'#239B56','KL5':'#B9770E','KL54':'#7D3C98','KL20':'#148F77'}
VSC={0:'#F2F3F4',1:'#FCF3CF',3:'#F9E79F',4:'#F5B041',5:'#C0392B'}
st =lambda s: kl[s]['ST'].split('-')[0]
import os as _os
_t1={r['Isolate']:r for r in csv.DictReader(
     open(_os.path.join(P,'submission_package','Tables','Table1.tsv')),delimiter='\t')}
HVP={k:(v['hvKp-p*']=='Yes') for k,v in _t1.items()}
LOCI=[('iuc','#C0392B',lambda s: {'iucA','iucB','iucC','iucD'}<=vf[s]),
      ('iro','#E74C3C',lambda s: {'iroB','iroC','iroD','iroN'}<=vf[s]),
      ('ybt','#884EA0',lambda s: {'irp1','irp2'}<=vf[s]),
      ('clb','#2E86C1',lambda s: {'clbA','clbB'}<=vf[s]),
      ('rmpA','#148F77',lambda s: 'rmpA' in vf[s]),
      ('rmpA2','#17A589',lambda s: kl[s]['rmpA2'] not in ('-','')),
      ('peg-344','#B9770E',lambda s: kl[s]['peg344'].startswith('present'))]
cnt=collections.Counter(g for s in order for g in pl[s])
REPS=[g for g,c in cnt.most_common() if c>=3]
amr={s:len([g for g in rf[s] if not INTR.match(g)]) for s in order}
AMAX=max(amr.values())

# ---------- canvas ----------
# Sized for a 180 mm (7.2 in) journal column. The tree and its annotation tracks
# have to stay side by side, so the canvas is narrowed and kept tall: the row
# pitch is unchanged and the point sizes below are what the reader sees.
fig=plt.figure(figsize=(6.6,9.0))
gs=GridSpec(2,2,width_ratios=[1.0,1.45],height_ratios=[1,0.24],wspace=0.02,hspace=0.04)
axT=fig.add_subplot(gs[0,0]); axA=fig.add_subplot(gs[0,1],sharey=axT); axL=fig.add_subplot(gs[1,:])
axL.axis('off')

# --- tree ---
segs=[]
def draw(nd):
    x,y=pos[id(nd)]
    if nd.children:
        ys=[pos[id(c)][1] for c in nd.children]
        segs.append(((x,min(ys)),(x,max(ys))))
        for c in nd.children:
            cx,cy=pos[id(c)]
            segs.append(((x,cy),(cx,cy))); draw(c)
draw(root)
for (x0,y0),(x1,y1) in segs: axT.plot([x0,x1],[y0,y1],color='#2C3E50',lw=1.3,solid_capstyle='round')
xmax=max(pos[id(t)][0] for t in tips)
def bdots(nd):
    if nd.children:
        sup=nd.support
        if sup is not None and sup>=70:
            x,y=pos[id(nd)]
            axT.scatter([x],[y],s=6+(sup-70)/30*34,color='#2C3E50',zorder=5,linewidths=0)
        for c in nd.children: bdots(c)
bdots(root)
for t in tips:
    x,y=pos[id(t)]
    axT.text(xmax*1.04,y,f'{t.name} | {kl[t.name]["ST"]} | {kl[t.name]["K_type"]}',
             va='center',fontsize=7.0,color='#1C2833')
sb=0.001
axT.plot([0,sb],[-2.0,-2.0],color='#2C3E50',lw=1.4)
axT.text(sb/2,-2.9,'0.001 subs/site',ha='center',fontsize=7)
axT.set_xlim(-xmax*0.02,xmax*1.70); axT.set_ylim(-3.6,n-0.3); axT.axis('off')

# --- annotation tracks ---
CW=1.0
x_st,x_kl,x_vs=0.0,1.15,2.30
x_hv=3.45
x_loci=4.90; x_pl=x_loci+len(LOCI)*1.1+1.1; x_amr=x_pl+len(REPS)*1.1+1.3
W=x_amr+6.6
def cell(ax,x,y,c,ec='white'):
    ax.add_patch(Rectangle((x,y-0.42),CW,0.84,facecolor=c,edgecolor=ec,lw=0.4))
for t in tips:
    s=t.name; y=pos[id(t)][1]
    cell(axA,x_st,y,PST.get(st(s),GREY))
    cell(axA,x_kl,y,PKL.get(kl[s]['K_locus'],GREY))
    v=int(kl[s]['virulence_score'])
    cell(axA,x_vs,y,VSC[v],ec='#85929E')
    axA.text(x_vs+CW/2,y,str(v),ha='center',va='center',fontsize=6.4,
             color='white' if v==5 else '#2C3E50')
    _hv = HVP.get(s,False)
    cell(axA,x_hv,y,'#C0392B' if _hv else '#ECF0F1',ec='#85929E')
    if _hv: axA.text(x_hv+CW/2,y,'+',ha='center',va='center',fontsize=6.4,color='white')
    for i,(nm,col,fn) in enumerate(LOCI):
        xc=x_loci+i*1.1+CW/2
        axA.scatter([xc],[y],s=46,marker='o',
                    facecolors=col if fn(s) else 'white',
                    edgecolors=col,linewidths=0.9,zorder=4)
    for i,g in enumerate(REPS):
        xc=x_pl+i*1.1
        axA.scatter([xc+CW*0.4],[y],s=52,marker='s',
                    facecolors='#2874A6' if g in pl[s] else 'white',
                    edgecolors='#AEB6BF',linewidths=0.6,zorder=4)
    if amr[s]>0:
        axA.add_patch(Rectangle((x_amr,y-0.34),amr[s]/AMAX*6.0,0.68,facecolor='#1F618D',edgecolor='none'))
        axA.text(x_amr+amr[s]/AMAX*6.0+0.12,y,str(amr[s]),va='center',fontsize=6.4,color='#1F618D')
for lbl,xc in [('ST',x_st+CW/2),('K locus',x_kl+CW/2),('Vir. score',x_vs+CW/2),('hvKp-p',x_hv+CW/2)]:
    axA.text(xc,n-0.1,lbl,rotation=90,ha='center',va='bottom',fontsize=7.4)
for i,(nm,_,_) in enumerate(LOCI):
    axA.text(x_loci+i*1.1+CW/2,n-0.1,nm,rotation=90,ha='center',va='bottom',fontsize=7.4)
for i,g in enumerate(REPS):
    axA.text(x_pl+i*1.1+CW*0.4,n-0.1,g.split('_')[0],rotation=90,ha='center',va='bottom',fontsize=7.0)
axA.text(x_amr+3.0,n-0.1,'Acquired AMR genes',rotation=90,ha='center',va='bottom',fontsize=7.4)
for gx in (0,5,10,15,20):
    axA.plot([x_amr+gx/AMAX*6.0]*2,[-0.6,n-0.6],color='#D5DBDB',lw=0.5,zorder=0)
    axA.text(x_amr+gx/AMAX*6.0,-1.2,str(gx),ha='center',fontsize=6.4,color='#7F8C8D')
axA.set_xlim(-0.3,W); axA.axis('off')

# --- legend ---
def leg(ax,x,title,items,shape='s',ncol=1,size=7):
    h=[Line2D([],[],marker=shape,ls='',ms=7,color=c,label=l) for l,c in items]
    l_=ax.legend(handles=h,title=title,loc='upper left',bbox_to_anchor=(x,1.0),
                 frameon=False,fontsize=size,ncol=ncol,handletextpad=0.4,columnspacing=1.0)
    l_.get_title().set_fontsize(size+0.5); l_.get_title().set_fontweight('bold')
    ax.add_artist(l_)
leg(axL,0.00,'ST',[(k,v) for k,v in PST.items()]+[('Other (15)',GREY)],ncol=2)
leg(axL,0.21,'K locus',[(k,v) for k,v in PKL.items()]+[('Other (7)',GREY)],ncol=2)
leg(axL,0.42,'Virulence score',[(str(k),v) for k,v in VSC.items()],ncol=3)
h=[Line2D([],[],marker='o',ls='',ms=7,color='#2C3E50',label=str(b),
          markersize=2.5+(b-70)/30*7.5) for b in (70,80,90,100)]
l2=axL.legend(handles=h,title='UFBoot support',loc='upper left',bbox_to_anchor=(0.68,1.0),
              frameon=False,fontsize=7,ncol=4,handletextpad=0.4,columnspacing=0.9)
l2.get_title().set_fontsize(7.5); l2.get_title().set_fontweight('bold'); axL.add_artist(l2)
axL.text(0.68,0.18,'Filled circle / square = present;  open = absent',fontsize=7,color='#566573',
         transform=axL.transAxes)

fig.subplots_adjust(left=0.02,right=0.995,top=0.965,bottom=0.01)
for ext in ('pdf','png'):
    fig.savefig(f'{OUT}/Figure2_core_genome_phylogeny.{ext}',dpi=400,bbox_inches='tight')
print('wrote Figure2_core_genome_phylogeny.pdf / .png')
print('plasmid replicon columns:',[g.split('_')[0] for g in REPS])
