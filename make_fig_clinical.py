#!/usr/bin/env python3
"""Figure 8 - clinical and antimicrobial-susceptibility characteristics (5 panels)."""
import csv, os, collections, itertools, random
from math import comb
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

P='.'; PK=f'{P}/submission_package'; OUT=f'{P}/07_figures'; os.makedirs(OUT,exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.linewidth':0.8,'pdf.fonttype':42})
HV='#C0392B'; NO='#D5DBDB'; EC='#34495E'; GRN='#148F77'; BLU='#5D6D7E'

def fisher(a,b,c,d):
    n=a+b+c+d
    def pr(x): return comb(a+b,x)*comb(c+d,a+c-x)/comb(n,a+c) if 0<=a+c-x<=c+d else 0
    o=pr(a); return sum(pr(x) for x in range(max(0,a+c-(c+d)),min(a+b,a+c)+1) if pr(x)<=o+1e-12)
num=lambda v: float(v) if str(v).replace('.','',1).replace('-','',1).isdigit() else np.nan

t1=[r for r in csv.DictReader(open(f'{PK}/Tables/Table1.tsv'),delimiter='\t')]
av=[r for r in t1 if r['Sex']!='Not available']
hv=lambda r: r['hvKp-p*']=='Yes'
ast=[r for r in csv.DictReader(open(f'{PK}/Supplementary_tables/TableS6.tsv'),delimiter='\t')]

# Laid out for a 180 mm (7.2 in) journal column: narrow and tall, so that the
# point sizes below are the sizes the reader actually sees.
fig=plt.figure(figsize=(6.7,9.0))
gs=fig.add_gridspec(3,2,height_ratios=[1.00,1.00,1.45],hspace=0.52,wspace=0.42)
axA=fig.add_subplot(gs[0,0]); axB=fig.add_subplot(gs[0,1])
axD=fig.add_subplot(gs[1,0]); axE=fig.add_subplot(gs[1,1])
axC=fig.add_subplot(gs[2,0:2])

# ---- A : specimen type x hvKp-p ----
ct=collections.Counter(r['Specimen'] for r in av)
sp=[s for s,_ in ct.most_common()][::-1]
ster={r['Specimen'] for r in av if r['Specimen category']=='Sterile site'}
pos=np.arange(len(sp))
h=[sum(1 for r in av if r['Specimen']==s and hv(r)) for s in sp]
n=[ct[s]-x for s,x in zip(sp,h)]
axA.barh(pos,h,color=HV,edgecolor=EC,lw=0.5,height=0.68,label='hvKp-p positive')
axA.barh(pos,n,left=h,color=NO,edgecolor=EC,lw=0.5,height=0.68,label='hvKp-p negative')
for y,(a,b) in enumerate(zip(h,n)):
    if a: axA.text(a/2,y,str(a),ha='center',va='center',fontsize=6.8,color='white')
    if b: axA.text(a+b/2,y,str(b),ha='center',va='center',fontsize=6.8,color='#2C3E50')
axA.set_yticks(pos); axA.set_yticklabels([(s+'  ◆' if s in ster else s) for s in sp],fontsize=7.4)
axA.set_xlabel('No. of isolates',fontsize=8); axA.set_xlim(0,16)
axA.set_title('A',loc='left',fontweight='bold',fontsize=12,x=-0.42,y=1.03)
axA.text(0.5,1.02,f'Specimen type ({len(av)} isolates with clinical records)',transform=axA.transAxes,
         ha='center',va='bottom',fontsize=7.4,color='#566573')
axA.text(0.99,0.03,'◆ normally sterile site',transform=axA.transAxes,ha='right',fontsize=6.4,color='#566573')
axA.legend(frameon=False,fontsize=6.9,loc='lower right',bbox_to_anchor=(1.0,0.10),handlelength=1.0)
axA.spines[['top','right']].set_visible(False)

# ---- B : two sampling windows ----
no=lambda r:int(r['Isolate'][1:])
b1=[r for r in av if no(r)<=18]; b2=[r for r in av if no(r)>=21]
tests=[('ST23 group',lambda r:r['ST'].startswith('ST23')),('hvKp-p positive',hv)]
w=0.33; xs=np.arange(len(tests))
for k,(lab,f) in enumerate(tests):
    a=sum(1 for r in b1 if f(r)); c=sum(1 for r in b2 if f(r))
    p1,p2=a/len(b1)*100,c/len(b2)*100
    axB.bar(k-w/2-0.02,p1,width=w,color=BLU,edgecolor=EC,lw=0.5,label='Jan-Feb 2025 (n=13)' if k==0 else '')
    axB.bar(k+w/2+0.02,p2,width=w,color='#AEB6BF',edgecolor=EC,lw=0.5,label='Mar-May 2026 (n=20)' if k==0 else '')
    axB.text(k-w/2-0.02,p1+1.6,f'{a}/{len(b1)}',ha='center',fontsize=6.8)
    axB.text(k+w/2+0.02,p2+1.6,f'{c}/{len(b2)}',ha='center',fontsize=6.8)
    pv=fisher(a,len(b1)-a,c,len(b2)-c); top=max(p1,p2)+9
    axB.plot([k-w/2-0.02]*2+[k+w/2+0.02]*2,[top-2.2,top,top,top-2.2],color='#566573',lw=0.7)
    axB.text(k,top+0.8,f'P = {pv:.2f}',ha='center',fontsize=6.9,color='#566573')
axB.set_xticks(xs); axB.set_xticklabels([t[0] for t in tests],fontsize=7.6)
axB.set_ylabel('% of isolates',fontsize=8); axB.set_ylim(0,88)
axB.set_title('B',loc='left',fontweight='bold',fontsize=12,x=-0.20,y=1.03)
axB.text(0.5,1.02,'Stability across two windows 13 months apart',transform=axB.transAxes,
         ha='center',va='bottom',fontsize=7.4,color='#566573')
axB.legend(frameon=False,fontsize=6.9,loc='upper left',handlelength=1.0)
axB.spines[['top','right']].set_visible(False)

# ---- D : hospital day at isolation ----
hd=[(r['Isolate'],num(r['Hospital day at isolation']),hv(r)) for r in t1]
hd=[x for x in hd if not np.isnan(x[1])]
random.seed(1)
for lab,msk,col in (('hvKp-p positive',True,HV),('hvKp-p negative',False,'#7F8C8D')):
    v=[d for _,d,h_ in hd if h_ is msk]
    axD.scatter(v,[random.uniform(-0.3,0.3) for _ in v],s=26,color=col,alpha=0.85,
                edgecolor='white',lw=0.5,label=f'{lab} (n={len(v)})',zorder=3)
axD.axvline(3,color=EC,lw=1.0,ls=(0,(4,2)))
axD.text(3.25,0.56,'hospital day 3\n(NHSN threshold)',fontsize=6.5,color=EC,va='top')
axD.set_xscale('log'); axD.set_xlim(1,160); axD.set_ylim(-0.75,0.75); axD.set_yticks([])
axD.set_xlabel('Hospital day at isolation (log scale)',fontsize=8)
axD.set_title('D',loc='left',fontweight='bold',fontsize=12,x=-0.20,y=1.03)
allv=[d for _,d,_ in hd]
axD.text(0.5,1.02,f'All {len(allv)} datable isolates were hospital-onset (median day {int(np.median(allv))})',
         transform=axD.transAxes,ha='center',va='bottom',fontsize=7.4,color='#566573')
axD.legend(frameon=False,fontsize=6.7,loc='lower right',handlelength=1.0)
axD.spines[['top','right','left']].set_visible(False)

# ---- C : antimicrobial non-susceptibility ----
drugs=[c for c in ast[0] if c not in ('Isolate','Panel','ESBL screen')]
rec=[]
for d in drugs:
    v=[r[d] for r in ast if r[d] not in ('NT','Withdrawn')]
    if not v: continue
    ns=sum(1 for x in v if x in ('R','I','SDD')); rec.append((d,ns,len(v),ns/len(v)*100))
rec.sort(key=lambda x:x[3])
CARB={'Imipenem','Meropenem','Ertapenem'}
pos=np.arange(len(rec))
cols=['#148F77' if d in CARB else ('#A93226' if p>=50 else BLU) for d,_,_,p in rec]
axC.barh(pos,[r[3] for r in rec],color=cols,edgecolor=EC,lw=0.4,height=0.70)
for y,(d,ns,t,p_) in enumerate(rec): axC.text(p_+1.4,y,f'{ns}/{t}',va='center',fontsize=6.6,color='#2C3E50')
axC.set_yticks(pos)
_l=axC.set_yticklabels([r[0] for r in rec],fontsize=6.9)
for _t,_r in zip(_l,rec):
    if _r[0] in CARB: _t.set_color(GRN); _t.set_fontweight('bold')
for _y,_r in enumerate(rec):
    if _r[0] in CARB: axC.plot([0],[_y],marker='|',ms=7,mew=1.6,color=GRN,clip_on=False)
axC.set_xlabel('% non-susceptible (R, I or SDD)',fontsize=8); axC.set_xlim(0,118); axC.set_xticks([0,25,50,75,100])
axC.set_title('C',loc='left',fontweight='bold',fontsize=12,x=-0.20,y=1.02)
axC.text(0.5,1.02,'Antimicrobial susceptibility (33 isolates, Table S6)',transform=axC.transAxes,
         ha='center',va='bottom',fontsize=7.4,color='#566573')
axC.text(0.985,0.05,'carbapenems (green): 0% non-susceptible',transform=axC.transAxes,
         ha='right',fontsize=6.5,color=GRN)
axC.spines[['top','right']].set_visible(False)

# ---- E : isolation orders track resistance, not virulence ----
io=[r for r in t1 if r['Concurrent isolation order'] in ('Yes','No')]
yes=[r for r in io if r['Concurrent isolation order']=='Yes']; nos=[r for r in io if r['Concurrent isolation order']=='No']
arg3=lambda r: num(r['No. acquired ARGs'])>=3
pairs=[('>=3 acquired\nresistance genes',arg3),('hvKp-p\npositive',hv)]
w=0.34
for k,(lab,f) in enumerate(pairs):
    a=sum(1 for r in yes if f(r)); c=sum(1 for r in nos if f(r))
    p1,p2=a/len(yes)*100,c/len(nos)*100
    axE.bar(k-w/2-0.02,p1,width=w,color='#A93226',edgecolor=EC,lw=0.5,label=f'Isolation order (n={len(yes)})' if k==0 else '')
    axE.bar(k+w/2+0.02,p2,width=w,color=NO,edgecolor=EC,lw=0.5,label=f'No isolation order (n={len(nos)})' if k==0 else '')
    axE.text(k-w/2-0.02,p1+2.2,f'{a}/{len(yes)}',ha='center',fontsize=6.8)
    axE.text(k+w/2+0.02,p2+2.2,f'{c}/{len(nos)}',ha='center',fontsize=6.8)
    pv=fisher(a,len(yes)-a,c,len(nos)-c); top=max(p1,p2)+14
    axE.plot([k-w/2-0.02]*2+[k+w/2+0.02]*2,[top-3,top,top,top-3],color='#566573',lw=0.7)
    axE.text(k,top+1.2,f'P = {pv:.3f}',ha='center',fontsize=6.9,
             color='#A93226' if pv<0.05 else '#566573')
axE.set_xticks(range(len(pairs))); axE.set_xticklabels([p[0] for p in pairs],fontsize=7.2)
axE.set_ylabel('% of isolates',fontsize=8); axE.set_ylim(0,112); axE.set_yticks([0,20,40,60,80])
axE.set_title('E',loc='left',fontweight='bold',fontsize=12,x=-0.21,y=1.02)
axE.text(0.5,1.02,'Isolation orders tracked resistance, not virulence',transform=axE.transAxes,
         ha='center',va='bottom',fontsize=7.4,color='#566573')
axE.legend(frameon=False,fontsize=6.7,loc='upper left',handlelength=1.0)
axE.spines[['top','right']].set_visible(False)
axE.text(0.5,-0.30,'Isolation orders were concurrent with the admission; the record does not\n'
                   'establish that an order was issued in response to this isolate.',
         transform=axE.transAxes,ha='center',va='top',fontsize=6.3,color='#566573')

for ext in ('pdf','png'):
    fig.savefig(f'{OUT}/Figure_clinical_ast.{ext}',dpi=400,bbox_inches='tight')
print('Figure 8 rebuilt (5 panels)')
print(f'  D: n={len(hd)} datable, median hospital day {np.median(allv):.0f}, min {min(allv):.0f}')
print(f'  E: isolation yes n={len(yes)} no n={len(nos)}')
