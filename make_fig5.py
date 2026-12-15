#!/usr/bin/env python3
"""Figure 5 - pan-genome composition and accessory genome structure."""
import csv, os, collections
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

P='.'; OUT=f'{P}/07_figures'; os.makedirs(OUT,exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.linewidth':0.8,'pdf.fonttype':42})

# summary_statistics.txt
stats={}
for line in open(f'{P}/04_tree/panaroo/summary_statistics.txt'):
    parts=line.rstrip('\n').split('\t')
    if len(parts)>=3: stats[parts[0]]=int(parts[-1])
core=stats['Core genes']; soft=stats['Soft core genes']
shell=stats['Shell genes']; cloud=stats['Cloud genes']; total=stats['Total genes']

# Rtab matrix
rows=list(csv.reader(open(f'{P}/04_tree/panaroo/gene_presence_absence.Rtab'),delimiter='\t'))
samples=rows[0][1:]
mat=np.array([[int(v) for v in r[1:]] for r in rows[1:]],dtype=np.int8)   # genes × samples
per_strain=mat.sum(axis=0)
freq=mat.sum(axis=1)

# Sized for a 180 mm (7.2 in) journal column: three rows of two instead of two
# rows of three, so the point sizes below are the sizes the reader actually sees.
fig=plt.figure(figsize=(7.2,9.5))
_gs=fig.add_gridspec(3,2,height_ratios=[1.0,1.0,1.05],hspace=0.50,wspace=0.40)
axA=fig.add_subplot(_gs[0,0]); axB=fig.add_subplot(_gs[0,1]); axC=fig.add_subplot(_gs[1,0])
axD=fig.add_subplot(_gs[1,1]); axE=fig.add_subplot(_gs[2,:])
COL={'Core':'#C0392B','Soft core':'#E67E22','Shell':'#2874A6','Cloud':'#85929E'}

# A) composition
lab=['Core\n(≥99%)','Soft core\n(95-99%)','Shell\n(15-95%)','Cloud\n(<15%)']
val=[core,soft,shell,cloud]; cols=list(COL.values())
w,_,at=axA.pie(val,colors=cols,startangle=90,counterclock=False,
               wedgeprops=dict(width=0.42,edgecolor='white',linewidth=1.5),
               autopct=lambda p:f'{p:.0f}%' if p>=5 else '',pctdistance=0.79,
               textprops=dict(fontsize=7.5,color='white',fontweight='bold'))
axA.text(0,0.08,f'{total:,}',ha='center',va='center',fontsize=15,fontweight='bold',color='#2C3E50')
axA.text(0,-0.14,'gene clusters',ha='center',va='center',fontsize=8,color='#566573')
axA.legend(handles=[Line2D([],[],marker='s',ls='',ms=8,color=c,label=f'{l.split(chr(10))[0]} {l.split(chr(10))[1]}  n={v:,}')
                    for l,c,v in zip(lab,cols,val)],
           loc='upper center',bbox_to_anchor=(0.5,0.02),frameon=False,fontsize=7,ncol=1)
axA.set_title('A   Pan-genome composition',loc='left',fontweight='bold',fontsize=10)

# B) gene frequency spectrum
axB.hist(freq,bins=np.arange(0.5,len(samples)+1.5,1),color='#2874A6',edgecolor='white',linewidth=0.5)
axB.axvline(len(samples)*0.95,color='#C0392B',ls='--',lw=1.1)
axB.text(len(samples)*0.95-0.5,axB.get_ylim()[1]*0.93,'95%',color='#C0392B',ha='right',fontsize=7.5)
axB.axvline(len(samples)*0.15,color='#85929E',ls='--',lw=1.1)
axB.text(len(samples)*0.15+0.5,axB.get_ylim()[1]*0.93,'15%',color='#85929E',fontsize=7.5)
axB.set_xlabel('No. of genomes carrying the gene'); axB.set_ylabel('No. of gene clusters')
axB.set_yscale('log'); axB.set_title('B   Gene frequency spectrum',loc='left',fontweight='bold',fontsize=10)
axB.spines[['top','right']].set_visible(False)

# C) pan-genome accumulation curve (Heaps' law)
rng=np.random.default_rng(42); NP=100; N=len(samples)
pan=np.zeros((NP,N)); cor=np.zeros((NP,N))
for p_ in range(NP):
    idx=rng.permutation(N); cum=np.zeros(mat.shape[0],dtype=np.int16)
    for k in range(N):
        cum+=mat[:,idx[k]]
        pan[p_,k]=(cum>0).sum(); cor[p_,k]=(cum==k+1).sum()
x=np.arange(1,N+1)
for arr,col,lab in ((pan,'#2874A6','Pan-genome'),(cor,'#C0392B','Core genome')):
    m=arr.mean(0); lo=np.percentile(arr,2.5,axis=0); hi=np.percentile(arr,97.5,axis=0)
    axC.fill_between(x,lo,hi,color=col,alpha=0.18,linewidth=0)
    axC.plot(x,m,color=col,lw=1.8,label=lab)
# Heaps' law exponent
gamma,logk=np.polyfit(np.log(x[2:]),np.log(pan.mean(0)[2:]),1)
axC.text(0.97,0.14,f'Heaps\' law  $\\gamma$ = {gamma:.2f}\n(open pan-genome)',
         transform=axC.transAxes,ha='right',fontsize=8,color='#2874A6')
axC.set_xlabel('No. of genomes sampled'); axC.set_ylabel('No. of gene clusters')
axC.set_title('C   Pan- and core-genome accumulation',loc='left',fontweight='bold',fontsize=10)
axC.legend(frameon=False,fontsize=8,loc='center right')
axC.spines[['top','right']].set_visible(False); axC.grid(ls=':',lw=0.5,alpha=0.5)
axC.set_xlim(0.5,N+0.5)

for ext in ('pdf','png'):
    fig.savefig(f'{OUT}/Figure5_pangenome.{ext}',dpi=400,bbox_inches='tight')
print('wrote Figure5_pangenome')
print(f'  core {core}, soft core {soft}, shell {shell}, cloud {cloud}, total {total}')
print(f'  genes per isolate {per_strain.min()}-{per_strain.max()} (median {int(np.median(per_strain))})')
print(f'  accessory genes per isolate {(per_strain-core).min()}-{(per_strain-core).max()}')

# ================= D / E : accessory-genome structure by lineage =================
import itertools, random
kl={r['strain']:r for r in csv.DictReader(open(f'{P}/02_typing/kleborate_key_columns.tsv'),delimiter='\t')}
def grp(s):
    if s=='A7': return 'K. quasipneumoniae'
    st=kl[s]['ST']
    return 'ST23 group' if st.startswith('ST23') else ('ST65 group' if st.startswith('ST65') else 'Other ST')
GC={'ST23 group':'#C0392B','ST65 group':'#E67E22','Other ST':'#5D6D7E','K. quasipneumoniae':'#884EA0'}
accmask=(freq>=1)&(freq<=len(samples)*0.95)
ACC=mat[accmask].T.astype(bool)                       # genomes x accessory genes
nG=len(samples)
D=np.zeros((nG,nG))
for i in range(nG):
    for j in range(i+1,nG):
        inter=np.logical_and(ACC[i],ACC[j]).sum(); uni=np.logical_or(ACC[i],ACC[j]).sum()
        D[i,j]=D[j,i]=1-inter/uni
# classical MDS
J=np.eye(nG)-np.ones((nG,nG))/nG
B=-0.5*J.dot(D**2).dot(J)
w,v=np.linalg.eigh(B); idx=np.argsort(w)[::-1]
w,v=w[idx],v[:,idx]
co=v[:,:2]*np.sqrt(np.maximum(w[:2],0))
ev=np.maximum(w,0)/np.maximum(w,0).sum()*100
for g in ('Other ST','ST65 group','ST23 group','K. quasipneumoniae'):
    m=[i for i,s in enumerate(samples) if grp(s)==g]
    axD.scatter(co[m,0],co[m,1],s=34,color=GC[g],edgecolor='white',lw=0.6,label=g,zorder=3)
_i53=samples.index('A53')
axD.scatter([co[_i53,0]],[co[_i53,1]],s=95,facecolor='none',edgecolor='#C0392B',lw=1.3,zorder=4)
axD.annotate('A53 (ST1265)',(co[_i53,0],co[_i53,1]),textcoords='offset points',xytext=(-16,-34),
             ha='center',fontsize=6.6,color='#C0392B',
             arrowprops=dict(arrowstyle='-',color='#C0392B',lw=0.7,shrinkB=7))
for tag,dx,dy in (('A10',7,-3),('A7',-3,9)):
    i=samples.index(tag)
    axD.annotate(tag,(co[i,0],co[i,1]),textcoords='offset points',xytext=(dx,dy),
                 fontsize=6.6,color='#2C3E50')
axD.set_xlabel(f'PCo 1 ({ev[0]:.0f}%)',fontsize=8); axD.set_ylabel(f'PCo 2 ({ev[1]:.0f}%)',fontsize=8)
axD.set_title('D   Accessory-genome ordination',loc='left',fontweight='bold',fontsize=10)
axD.legend(frameon=False,fontsize=6.8,loc='lower right',handletextpad=0.3,bbox_to_anchor=(1.0,0.07))
axD.spines[['top','right']].set_visible(False); axD.grid(ls=':',lw=0.5,alpha=0.5); axD.set_axisbelow(True)
st23=[i for i,s in enumerate(samples) if grp(s)=='ST23 group']
oth=[i for i,s in enumerate(samples) if grp(s) not in ('ST23 group','K. quasipneumoniae')]
m23=np.median([D[i,j] for i,j in itertools.combinations(st23,2)])
mot=np.median([D[i,j] for i,j in itertools.combinations(oth,2)])
_y0,_y1=axD.get_ylim(); axD.set_ylim(_y0-0.115,_y1)     # clear space below the lowest points
axD.text(0.02,0.015,f'median pairwise Jaccard   ST23 group {m23:.2f}  ·  other STs {mot:.2f}',
         transform=axD.transAxes,fontsize=6.5,color='#566573',va='bottom')
_d53=sorted((np.hypot(co[_i53,0]-co[j,0],co[_i53,1]-co[j,1]),samples[j])
            for j in range(nG) if j!=_i53)[:3]

def accum(idx,reps=200,seed=1):
    rnd=random.Random(seed); out=[]
    for _ in range(reps):
        o=list(idx); rnd.shuffle(o); cum=np.zeros(ACC.shape[1],bool); c=[]
        for k in o: cum|=ACC[k]; c.append(cum.sum())
        out.append(c)
    return np.array(out)
K=len(st23)
A23=accum(st23); AOT=accum(oth[:K] if len(oth)>=K else oth)
AOTfull=accum(oth)
x=np.arange(1,K+1)
for arr,col,lab in ((A23,'#C0392B',f'ST23 group (n={K})'),(AOT[:, :K],'#5D6D7E',f'Non-ST23, matched sample (n={K})')):
    axE.plot(x,arr.mean(0),color=col,lw=1.6,label=lab,zorder=3)
    axE.fill_between(x,np.percentile(arr,2.5,axis=0),np.percentile(arr,97.5,axis=0),color=col,alpha=0.16,lw=0)
axE.set_xlabel('No. of genomes sampled',fontsize=8)
axE.set_ylabel('Cumulative accessory gene clusters',fontsize=8)
axE.set_title('E   Accessory-genome accumulation within and outside the dominant clone',
              loc='left',fontweight='bold',fontsize=10)
axE.legend(frameon=False,fontsize=7.4,loc='upper left')
axE.spines[['top','right']].set_visible(False); axE.grid(ls=':',lw=0.5,alpha=0.5); axE.set_axisbelow(True)
axE.set_xlim(0.6,K+0.4)
axE.annotate(f'{A23.mean(0)[-1]:.0f}',(K,A23.mean(0)[-1]),textcoords='offset points',xytext=(6,-2),
             fontsize=7,color='#C0392B')
axE.annotate(f'{AOT[:, :K].mean(0)[-1]:.0f}',(K,AOT[:, :K].mean(0)[-1]),textcoords='offset points',
             xytext=(6,-2),fontsize=7,color='#5D6D7E')

for ext in ('pdf','png'):
    fig.savefig(f'{OUT}/Figure5_pangenome.{ext}',dpi=400,bbox_inches='tight')
print(f'  D: PCo1 {ev[0]:.0f}%, PCo2 {ev[1]:.0f}%; Jaccard ST23 {m23:.3f} vs other {mot:.3f}')
print(f'  E: {K} genomes -> ST23 {A23.mean(0)[-1]:.0f} vs non-ST23 {AOT[:,:K].mean(0)[-1]:.0f} accessory clusters')
