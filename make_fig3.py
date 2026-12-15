#!/usr/bin/env python3
"""Figure 3 - ST23 clonal group: recombination-filtered phylogeny + pairwise SNP distances."""
import csv, os, re
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.gridspec import GridSpec

P='.'; OUT=os.path.join(P,'07_figures'); os.makedirs(OUT,exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.linewidth':0.8,'pdf.fonttype':42})

# ---------- minimal Newick parser ----------
class N:
    __slots__=('name','bl','ch')
    def __init__(s,name='',bl=0.0): s.name=name; s.bl=bl; s.ch=[]
def parse(nw):
    nw=nw.strip().rstrip(';'); pos=[0]
    def node():
        n=N()
        if nw[pos[0]]=='(':
            pos[0]+=1
            while True:
                n.ch.append(node())
                if nw[pos[0]]==',': pos[0]+=1
                else: break
            pos[0]+=1                      # ')'
        m=re.match(r"[^,():]*",nw[pos[0]:]); n.name=m.group(0); pos[0]+=m.end()
        if pos[0]<len(nw) and nw[pos[0]]==':':
            pos[0]+=1
            m=re.match(r"[-0-9.eE]+",nw[pos[0]:]); n.bl=float(m.group(0)); pos[0]+=m.end()
        return n
    return node()

root=parse(open(os.path.join(P,'05_recomb','gubbins.final_tree.tre')).read())

LBL={'Reference':'NTUH-K2044 (ref.)'}
tips=[]
def collect(n):
    if not n.ch: tips.append(n)
    else:
        for c in n.ch: collect(c)
collect(root)
ypos={}; 
for i,t in enumerate(tips): ypos[id(t)]=len(tips)-1-i
def ycoord(n):
    if not n.ch: return ypos[id(n)]
    v=np.mean([ycoord(c) for c in n.ch]); ypos[id(n)]=v; return v
ycoord(root)

# Sized for a 180 mm (7.2 in) journal column: the tree and the scatter share the
# top row and the SNP matrix, which needs square cells, takes the row below.
fig=plt.figure(figsize=(7.2,8.0))
gs=GridSpec(2,2,height_ratios=[0.78,1.0],width_ratios=[1.0,1.0],hspace=0.34,wspace=0.42)
axT=fig.add_subplot(gs[0,0]); axS=fig.add_subplot(gs[0,1]); axH=fig.add_subplot(gs[1,:])

# ---------- A) phylogeny ----------
segs=[]
def draw(n,x0):
    x1=x0+n.bl; y=ypos[id(n)]
    segs.append(((x0,y),(x1,y)))
    if n.ch:
        ys=[ypos[id(c)] for c in n.ch]
        segs.append(((x1,min(ys)),(x1,max(ys))))
        for c in n.ch: draw(c,x1)
draw(root,0.0)
for (x0,y0),(x1,y1) in segs:
    axT.plot([x0,x1],[y0,y1],color='#2C3E50',lw=1.4,solid_capstyle='round')
xmax=max(max(s[0][0],s[1][0]) for s in segs)
for t in tips:
    x=0.0; 
    def depth(n,acc=0.0,target=None):
        acc+=n.bl
        if n is target: return acc
        for c in n.ch:
            r=depth(c,acc,target)
            if r is not None: return r
        return None
    x=depth(root,0.0,t)
    nm=LBL.get(t.name,t.name)
    isref = t.name=='Reference'
    axT.text(x+xmax*0.015,ypos[id(t)],nm,va='center',fontsize=7.0,
             style='italic' if isref else 'normal',
             color='#7F8C8D' if isref else '#C0392B',
             fontweight='normal' if isref else 'bold')
axT.set_xlabel('SNPs (recombination-filtered)')
axT.set_title('A   ST23 group, Gubbins tree',loc='left',fontweight='bold',fontsize=10)
axT.set_ylim(-0.8,len(tips)-0.2); axT.set_xlim(-xmax*0.02,xmax*1.32)
axT.spines[['top','right','left']].set_visible(False); axT.set_yticks([])

# ---------- B) pairwise SNP distance heat map ----------
rows=list(csv.reader(open(os.path.join(P,'05_recomb','snp_distances_nonrecomb.tsv')),delimiter='\t'))
hdr=rows[0][1:]; D={}
for r in rows[1:]:
    for j,v in enumerate(r[1:]): D[(r[0],hdr[j])]=int(v)
order=[t.name for t in tips if t.name in hdr]
M=np.array([[D[(a,b)] for b in order] for a in order],dtype=float)
np.fill_diagonal(M,np.nan)
im=axH.imshow(M,cmap='YlOrRd',vmin=0,vmax=np.nanmax(M))
axH.set_xticks(range(len(order))); axH.set_xticklabels(order,rotation=90,fontsize=7.0)
axH.set_yticks(range(len(order))); axH.set_yticklabels(order,fontsize=7.0)
for i in range(len(order)):
    for j in range(len(order)):
        if i!=j:
            axH.text(j,i,int(M[i,j]),ha='center',va='center',fontsize=5.6,
                     color='white' if M[i,j]>np.nanmax(M)*0.6 else '#2C3E50')
axH.set_title('B   Pairwise SNP distances within the ST23 group',loc='left',fontweight='bold',fontsize=10)
cb=fig.colorbar(im,ax=axH,fraction=0.042,pad=0.02); cb.set_label('SNPs',fontsize=8); cb.ax.tick_params(labelsize=7)
axH.text(0.0,-0.185,'Minimum pairwise distance = %d SNPs; no pair below the ≤25-SNP\nthreshold commonly used to infer recent transmission.'%int(np.nanmin(M)),
         transform=axH.transAxes,fontsize=7.4,color='#424949',va='top')

fig.tight_layout(pad=1.2)

# --- C) pairwise SNP distance versus interval between collection dates ---
import csv as _csv, itertools as _it, datetime as _dt, os as _os
_t1={r['Isolate']:r for r in _csv.DictReader(open(_os.path.join(P,'submission_package','Tables','Table1.tsv')),delimiter='\t')}
_D={}
_rows=list(_csv.DictReader(open(_os.path.join(P,'08_tables','TableS2_ST23_SNP_distances.tsv')),delimiter='\t'))
_k0=list(_rows[0])[0]
for r in _rows:
    for c in list(r)[1:]:
        if r[c] not in ('','-'): _D[(r[_k0],c)]=int(float(r[c]))
_dated={k:_dt.date.fromisoformat(v['Collection date']) for k,v in _t1.items()
        if v['ST'].startswith('ST23') and v['Collection date'][:4].isdigit()}
_x=[];_y=[];_lab=[]
for a,b in _it.combinations(sorted(_dated),2):
    d=_D.get((a,b),_D.get((b,a)))
    if d is None: continue
    _x.append(abs((_dated[a]-_dated[b]).days)); _y.append(d); _lab.append((a,b))
axS.scatter(_x,_y,s=34,color='#C0392B',alpha=0.8,edgecolor='white',lw=0.6,zorder=3)
axS.axhline(25,color='#34495E',lw=0.9,ls=(0,(4,2)))
axS.text(max(_x)*0.99,30,'25-SNP transmission-cluster criterion',ha='right',va='bottom',
         fontsize=6.6,color='#34495E')
_near=sorted([(xi,yi,a,b) for xi,yi,(a,b) in zip(_x,_y,_lab) if xi<=7],key=lambda t:-t[1])
for _i,(xi,yi,a,b) in enumerate(_near):
    _dy=(16,-16,-2)[_i] if len(_near)==3 else (14 if _i%2==0 else -14)
    axS.annotate(f'{a}-{b}: {xi} d, {yi} SNPs',(xi,yi),textcoords='offset points',
                 xytext=(13,_dy),fontsize=6.3,color='#A93226',va='center',
                 arrowprops=dict(arrowstyle='-',color='#A93226',lw=0.5,shrinkB=3))
axS.set_xlabel('Days between collection',fontsize=8.5)
axS.set_ylabel('Pairwise SNP distance',fontsize=8.5)
axS.set_ylim(0,max(_y)*1.12); axS.set_xlim(-18,max(_x)*1.34)
axS.set_title('C   SNP distance vs sampling interval',loc='left',fontweight='bold',fontsize=10)
axS.spines[['top','right']].set_visible(False)
axS.grid(ls=':',lw=0.5,alpha=0.5); axS.set_axisbelow(True)
print(f'  panel C: {len(_x)} pairs from {len(_dated)} dated ST23 isolates; '
      f'min {min(_y)} SNPs, pairs <=7 d apart: {[(a,b,x,y) for x,y,(a,b) in zip(_x,_y,_lab) if x<=7]}')

for ext in ('pdf','png'):
    fig.savefig(os.path.join(OUT,f'Figure3_ST23_clonal_structure.{ext}'),dpi=400,bbox_inches='tight')
print('wrote: 07_figures/Figure3_ST23_clonal_structure.pdf / .png')
print('leaf order:', order)
