#!/usr/bin/env python3
"""Carriage of biofilm-associated genes, and verification of the fimbrial-island deletion in A53."""
import csv, re, os, gzip, collections, pickle
import mappy
import statistics as S

OUT='27_biofilm'; os.makedirs(OUT,exist_ok=True)
def rd(fn):
    d={};n=None;b=[]
    for ln in open(fn):
        if ln.startswith('>'):
            if n: d[n]=''.join(b)
            n=ln[1:].strip().split()[0]; b=[]
        else: b.append(ln.strip().upper())
    if n: d[n]=''.join(b)
    return d

# ---------- 1) carriage table ----------
Sx=lambda f: re.sub(r'\.fasta$','',f.split('/')[-1])
vf=collections.defaultdict(set)
for r in csv.DictReader(open('02_typing/vfdb.tsv'),delimiter='\t'): vf[Sx(r['#FILE'])].add(r['GENE'])
kl={r['strain']:r for r in csv.DictReader(open('02_typing/kleborate_key_columns.tsv'),delimiter='\t')}
rows=list(csv.reader(open('04_tree/panaroo/gene_presence_absence.Rtab'),delimiter='\t'))
pan_s=rows[0][1:]
pan={r[0].split('~~~')[-1]:{pan_s[j]:int(x) for j,x in enumerate(r[1:])} for r in rows[1:]}
MRK=['mrkA','mrkB','mrkC','mrkD','mrkF','mrkH','mrkI','mrkJ']
FIM=['fimA','fimB','fimC','fimD','fimE','fimF','fimG','fimH','fimI','fimK']
EXO=['pgaA','pgaD','bcsE','bcsG','bcsO']
REG=['rcsA','rcsB','rcsC','csrD']
strains=sorted(vf, key=lambda s:(kl.get(s,{}).get('ST','zz'),s))
with open(f'{OUT}/biofilm_gene_carriage.tsv','w',newline='') as f:
    w=csv.writer(f,delimiter='\t')
    w.writerow(['Isolate','ST','K locus','Virulence score',
                'Type 3 fimbriae (mrk, /8)','Type 1 fimbriae (fim, /10)',
                'PGA/cellulose (/5)','Rcs & csrD (/4)','Absent genes'])
    for s in strains:
        k=kl.get(s,{})
        m=[g for g in MRK if g in vf[s]]; fi=[g for g in FIM if g in vf[s]]
        ex=[g for g in EXO if pan.get(g,{}).get(s,0)]; rg=[g for g in REG if pan.get(g,{}).get(s,0)]
        absent=[g for g in MRK+FIM if g not in vf[s]]+[g for g in EXO+REG if not pan.get(g,{}).get(s,0)]
        w.writerow([s,k.get('ST','NA'),k.get('K_locus','NA'),k.get('virulence_score','NA'),
                    len(m),len(fi),len(ex),len(rg),'; '.join(absent)])
print('table written:',f'{OUT}/biofilm_gene_carriage.tsv')

# ---------- 2) coverage profiles for A53 and A11 ----------
cp=f'{OUT}/coverage_4.34-4.46Mb.pkl'
if not os.path.exists(cp):
    ref=rd('05_recomb/NTUH-K2044.fasta'); R=ref[max(ref,key=lambda k:len(ref[k]))]
    S0,E0=4_340_000,4_460_000
    A=mappy.Aligner(seq=R[S0:E0],preset='sr',n_threads=4); L=E0-S0
    def prof(path,cap=6_000_000):
        cov=[0]*L; n=0
        for fn in (path,path.replace('_R1','_R2')):
            with gzip.open(fn,'rt') as fh:
                while True:
                    h=fh.readline()
                    if not h: break
                    sq=fh.readline().strip(); fh.readline(); fh.readline()
                    n+=1
                    if n>cap: break
                    for hit in A.map(sq):
                        if hit.mlen<80: continue
                        for i in range(hit.r_st,min(hit.r_en,L)): cov[i]+=1
                        break
        return cov
    # Read sets are not part of this repository. Set READS_DIR to the directory holding the
    # quality-filtered FASTQ files, or set READS_A53 / READS_A11 to the two files directly.
    _rd = os.environ.get('READS_DIR', 'reads')
    P = {'A53': os.environ.get('READS_A53', os.path.join(_rd, 'A53.HQ_R1.fq.gz')),
         'A11': os.environ.get('READS_A11', os.path.join(_rd, 'A11.HQ_R1.fq.gz'))}
    for _s, _p in P.items():
        if not os.path.exists(_p):
            raise SystemExit(f'read file for {_s} not found at {_p}; set READS_DIR or READS_{_s}')
    pickle.dump({'S0':S0,'E0':E0,**{k:bytes(min(v,255) for v in prof(p)) for k,p in P.items()}},open(cp,'wb'))
    print('coverage profiles cached')
print('OK')

# ---------- 3) figure ----------
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.gridspec import GridSpec
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.linewidth':0.8,'pdf.fonttype':42})
RED='#C0392B'; BLU='#2874A6'; GRY='#D5D8DC'
d=pickle.load(open(cp,'rb')); S0=d['S0']
fig=plt.figure(figsize=(7.2,7.4))
gs=GridSpec(2,1,height_ratios=[1.45,1],hspace=0.33,left=0.115,right=0.985,top=0.935,bottom=0.075)

# A: carriage heat map
axA=fig.add_subplot(gs[0])
GEN=MRK+FIM+EXO+REG
mat=[]
for s in strains:
    row=[]
    for g in GEN:
        row.append(1 if (g in vf[s] if g in MRK+FIM else pan.get(g,{}).get(s,0)) else 0)
    mat.append(row)
for i,row in enumerate(mat):
    for j,v in enumerate(row):
        c = (RED if GEN[j] in MRK else BLU if GEN[j] in FIM else '#239B56' if GEN[j] in EXO else '#B9770E') if v else '#F4F6F6'
        axA.add_patch(Rectangle((j,len(strains)-1-i),1,1,fc=c,ec='white',lw=0.4))
axA.set_xlim(0,len(GEN)); axA.set_ylim(0,len(strains))
axA.set_xticks([x+0.5 for x in range(len(GEN))]); axA.set_xticklabels(GEN,rotation=90,fontsize=6,style='italic')
axA.set_yticks([len(strains)-1-i+0.5 for i in range(len(strains))])
axA.set_yticklabels([f"{s} ({kl.get(s,{}).get('ST','?')})" for s in strains],fontsize=5.6)
for lbl,x0,x1,c in [('Type 3 fimbriae',0,len(MRK),RED),('Type 1 fimbriae',len(MRK),len(MRK)+len(FIM),BLU),
                    ('PGA / cellulose',len(MRK)+len(FIM),len(MRK)+len(FIM)+len(EXO),'#239B56'),
                    ('Rcs / csrD',len(GEN)-len(REG),len(GEN),'#B9770E')]:
    axA.add_patch(Rectangle((x0,len(strains)+0.35),x1-x0,0.8,fc=c,ec='none',clip_on=False))
    axA.text((x0+x1)/2,len(strains)+1.9,lbl,ha='center',fontsize=6.6,color=c,fontweight='bold')
axA.tick_params(length=0); [axA.spines[s].set_visible(False) for s in axA.spines]
fig.text(0.012,0.975,'A',fontsize=12,fontweight='bold',va='top',ha='left')

# B: coverage profile
axB=fig.add_subplot(gs[1]); B=2000
for lab,col in (('A11',BLU),('A53',RED)):
    c=d[lab]; xs=[];ys=[]
    for s in range(0,len(c),B):
        seg=c[s:s+B]; xs.append((S0+s+B/2)/1e6); ys.append(sum(seg)/len(seg))
    axB.plot(xs,ys,lw=0.9,color=col,label=f"{lab}"+(" (ST1265)" if lab=='A53' else " (ST23, control)"))
axB.axvspan(4367305/1e6,4404335/1e6,fc=GRY,alpha=0.5,ec='none',zorder=0)
axB.set_ylim(-35,330)
axB.text((4367305+4404335)/2e6,258,'≈37 kb deletion in A53',ha='center',fontsize=7.2,color='#566573')
for nm,a,b in [('mrk',4366048,4373776),('fim',4378440,4388593)]:
    axB.annotate(nm,xy=((a+b)/2e6,0),xytext=((a+b)/2e6,-28),fontsize=7,style='italic',ha='center',
                 color='#566573',annotation_clip=False)
axB.set_xlabel('Position on the NTUH-K2044 chromosome (Mb)',fontsize=7.5)
axB.set_ylabel('Read depth (2 kb mean)',fontsize=7.5)
axB.set_xlim(4.34,4.46)
for s in ('top','right'): axB.spines[s].set_visible(False)
axB.legend(loc='upper right',bbox_to_anchor=(1.0,1.0),frameon=False,fontsize=7.2,
           handlelength=1.6,labelspacing=0.35)
fig.text(0.012,0.415,'B',fontsize=12,fontweight='bold',va='top',ha='left')
fig.savefig(f'{OUT}/Figure_biofilm_genes.pdf'); fig.savefig(f'{OUT}/Figure_biofilm_genes.png',dpi=400)
print('figure written')
