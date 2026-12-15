#!/usr/bin/env python3
"""Figure 4 - lineage-resolved virulence architecture (4 panels). Replaces the
former 131-gene VFDB heatmap, which duplicated the Figure 2 annotation tracks."""
import csv, re, os, sys, collections
sys.path.insert(0, os.path.dirname(__file__))
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle
from treeutil import parse, midpoint_root, layout

P='.'; OUT=f'{P}/07_figures'; os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.linewidth':0.8,'pdf.fonttype':42})
S=lambda f: re.sub(r'\.fasta$','',str(f).split('/')[-1])

kl={r['strain']:r for r in csv.DictReader(open(f'{P}/02_typing/kleborate_key_columns.tsv'),delimiter='\t')}
pf={S(r['#FILE']):r for r in csv.DictReader(open(f'{P}/02_typing/plasmidfinder_matrix.tsv'),delimiter='\t')}
vf=collections.defaultdict(set)
for r in csv.DictReader(open(f'{P}/02_typing/vfdb.tsv'),delimiter='\t'): vf[S(r['#FILE'])].add(r['GENE'])

root=midpoint_root(parse(open(f'{P}/04_tree_37/crkp37_ufboot.treefile').read()))
_pos,tips=layout(root)
order=[t.name for t in tips]
order=[s for s in order if s in kl]
order+= [s for s in sorted(kl,key=lambda x:(len(x),x)) if s not in order]   # A7 last
NA7=len([s for s in order if s!='A7'])

def lin(v):
    """'ybt 1; ICEKp10 (truncated)' -> ('1','ICEKp10',True)"""
    v=(v or '-').strip()
    if v in ('-',''): return (None,None,False)
    tr='truncated' in v or 'partial' in v
    head=v.split(';')[0].strip()
    veh=v.split(';')[1].strip() if ';' in v else ''
    veh=re.sub(r'\s*\((truncated|partial)\)','',veh).strip()
    m=re.search(r'([0-9]+[A-Z]?)',head)
    return (m.group(1) if m else '?', veh, tr)

def pct(v, present_is_full=False):
    """Percentage of reference length Kleborate reports, or None if it reports none.
    A carried-but-unquantified allele (e.g. 'rmpA2_8*') must not be read as 100%.
    For peg-344 Kleborate writes a bare 'present' when the gene is intact, so that
    one value does mean full length: callers pass present_is_full=True."""
    m=re.search(r'([0-9.]+)%',v or '')
    if m: return float(m.group(1))
    if present_is_full and (v or '').strip().lower()=='present': return 100.0
    return None

carried = lambda v: (v or '-').strip() not in ('-','')
trunc_flag = lambda v: ('*' in (v or '')) or ('truncat' in (v or '').lower())

def hasrep(s):
    v=str(pf.get(s,{}).get('repB_KLEB_VIR','')).strip()
    return v not in ('','0','-','NA','.')

CLB=lambda s: any(g.lower().startswith('clb') for g in vf[s])
PAL={'1':'#C0392B','2':'#E67E22','2A':'#D4AC0D','3':'#2E86C1','4':'#8E44AD','9':'#16A085',
     '10':'#2980B9','12':'#7F8C8D','17':'#A93226','19':'#117A65'}
GREY='#EAEDED'

# Sized for a 180 mm (7.2 in) journal column: panel A keeps the full width, B and
# C share the middle row and D takes the bottom, so the point sizes below hold.
fig=plt.figure(figsize=(7.2,9.6))
gs=fig.add_gridspec(3,2,height_ratios=[2.35,1.0,0.95],hspace=0.52,wspace=0.34)

# ---------------- Panel A : lineage-resolved locus matrix ----------------
axA=fig.add_subplot(gs[0,:])
COLS=[('iuc','$iuc$'),('iro','$iro$'),('ybt','$ybt$'),
      ('clb','$clb$'),('rmp','$rmp$'),('rmpA2','$rmpA2$'),
      ('peg344','$peg$-344'),('vir','KpVP-1\nreplicon')]
for i,s in enumerate(order):
    y=NA7-1-i if s!='A7' else -1.6
    r=kl[s]
    for j,(key,_) in enumerate(COLS):
        txt=''; fc=GREY; ec='#AEB6BF'; hatch=None
        if key in ('iuc','iro','ybt','rmp'):
            num,veh,tr=lin(r[key])
            if num: fc=PAL.get(num,'#5D6D7E'); txt=num; hatch='///' if tr else None
        elif key=='clb':
            if CLB(s): fc='#2E86C1'; txt='+'
        elif key=='rmpA2':
            v=r['rmpA2']
            if carried(v):
                p=pct(v)
                if p is not None:
                    fc='#148F77' if p>=90 else '#A2D9CE'; txt=f'{p:.0f}'
                else:
                    fc='#A2D9CE'; hatch='///'          # truncated, length not reported
        elif key=='peg344':
            v=r['peg344']
            if carried(v):
                if trunc_flag(v):
                    fc='#A2D9CE'; hatch='///'          # truncated: scored absent in Table 1
                else:
                    fc='#148F77'; txt='+'
        elif key=='vir':
            if hasrep(s): fc='#884EA0'; txt='+'
        axA.add_patch(Rectangle((j,y-0.42),0.86,0.84,fc=fc,ec=ec,lw=0.5,hatch=hatch))
        if txt: axA.text(j+0.43,y,txt,ha='center',va='center',fontsize=6.0,
                         color='white' if fc not in (GREY,'#A2D9CE') else '#2C3E50')
    _lab=f'{s} | {r["ST"]} | {r["K_locus"]}'
    if s=='A7': _lab+='  |  $K.\\ quasipneumoniae$'
    axA.text(-0.25,y,_lab,ha='right',va='center',fontsize=6.0)
axA.axhline(-0.75,color='#34495E',lw=0.7,ls=(0,(4,2)))
axA.set_xlim(-4.0,len(COLS)+0.1); axA.set_ylim(-2.4,NA7+0.9)
axA.set_xticks([j+0.43 for j in range(len(COLS))])
axA.set_xticklabels([c[1] for c in COLS],fontsize=7.4)
axA.xaxis.set_ticks_position('top'); axA.xaxis.set_label_position('top')
axA.set_yticks([]);  [axA.spines[s].set_visible(False) for s in axA.spines]
axA.tick_params(axis='x',length=0)
axA.set_title('A',loc='left',fontweight='bold',fontsize=12,x=-0.045,y=1.045)
hs=[Rectangle((0,0),1,1,fc=PAL[k],ec='#AEB6BF',lw=.5) for k in ('1','2','2A','3','4','9')]
hs+=[Rectangle((0,0),1,1,fc='#5D6D7E',ec='#AEB6BF',lw=.5),
     Rectangle((0,0),1,1,fc='#148F77',ec='#AEB6BF',lw=.5),
     Rectangle((0,0),1,1,fc='#A2D9CE',ec='#AEB6BF',lw=.5),
     Rectangle((0,0),1,1,fc='#95A5A6',ec='#AEB6BF',lw=.5,hatch='///'),
     Rectangle((0,0),1,1,fc=GREY,ec='#AEB6BF',lw=.5)]
axA.legend(hs,['lineage 1','2','2A','3','4','9','other lineage',
               '$\\geq$90% of reference length','<90% of reference length',
               'truncated / partial','absent'],
           loc='upper left',bbox_to_anchor=(0.012,-0.02),ncol=6,frameon=False,fontsize=6.9,
           handlelength=1.0,columnspacing=1.0,handletextpad=0.4)

# ---------------- Panel B : ybt lineage / ICE composition ----------------
axB=fig.add_subplot(gs[1,0])
cnt=collections.Counter()
for s in order:
    num,veh,tr=lin(kl[s]['ybt'])
    if num: cnt[(num,veh or 'unknown',tr)]+=1
keys=sorted(cnt,key=lambda k:(-cnt[k],k[0]))
lab=[f'$ybt$ {k[0]}  {k[1]}'+(' *' if k[2] else '') for k in keys]
val=[cnt[k] for k in keys]
cols=[PAL.get(k[0],'#5D6D7E') for k in keys]
bars=axB.bar(range(len(keys)),val,color=cols,edgecolor='#34495E',linewidth=0.5,width=0.72)
for b,v in zip(bars,val): axB.text(b.get_x()+b.get_width()/2,v+0.08,str(v),ha='center',fontsize=6.6)
axB.set_xticks(range(len(keys))); axB.set_xticklabels(lab,fontsize=6.0,rotation=38,ha='right',rotation_mode='anchor')
axB.set_ylabel('No. of isolates',fontsize=8); axB.set_ylim(0,max(val)*1.22)
axB.set_title('B',loc='left',fontweight='bold',fontsize=12,x=-0.20,y=1.03)
axB.text(0.5,1.03,f'{len(keys)} distinct $ybt$ lineage / ICE combinations in {sum(val)} carriers',
         transform=axB.transAxes,ha='center',va='bottom',fontsize=7.0,color='#566573')
axB.spines['top'].set_visible(False); axB.spines['right'].set_visible(False)
axB.text(0.99,0.95,'* truncated',transform=axB.transAxes,ha='right',fontsize=6.3,color='#566573')

# ---------------- Panel C : iuc lineage x KpVP-1 replicon ----------------
axC=fig.add_subplot(gs[1,1])
groups=['iuc 1','iuc 2','iuc 2A','iuc 3','-']
glab=['$iuc$ 1','$iuc$ 2','$iuc$ 2A','$iuc$ 3','no $iuc$']
pos_=np.arange(len(groups))
withr=[sum(1 for s in order if kl[s]['iuc']==g and hasrep(s)) for g in groups]
nor  =[sum(1 for s in order if kl[s]['iuc']==g and not hasrep(s)) for g in groups]
axC.bar(pos_,withr,color='#884EA0',edgecolor='#34495E',lw=0.5,width=0.66,label='KpVP-1 replicon present')
axC.bar(pos_,nor,bottom=withr,color='#E5E8E8',edgecolor='#34495E',lw=0.5,width=0.66,label='absent')
for x,(a,b) in enumerate(zip(withr,nor)):
    if a: axC.text(x,a/2,str(a),ha='center',va='center',fontsize=6.8,color='white')
    if b: axC.text(x,a+b/2,str(b),ha='center',va='center',fontsize=6.8,color='#2C3E50')
for x,g in enumerate(groups):          # name the singleton lineages directly
    mem=[s_ for s_ in order if kl[s_]['iuc']==g]
    if 0 < len(mem) <= 2:
        axC.text(x,withr[x]+nor[x]+0.6,', '.join(mem),ha='center',va='bottom',
                 fontsize=6.4,color='#A93226' if 'A10' in mem else '#566573')
axC.set_xticks(pos_); axC.set_xticklabels(glab,fontsize=7.2)
axC.set_ylabel('No. of isolates',fontsize=8); axC.set_ylim(0,29)
axC.set_title('C',loc='left',fontweight='bold',fontsize=12,x=-0.20,y=1.03)
axC.text(0.5,1.03,'All 26 $iuc$ 1 isolates carry the KpVP-1 replicon',
         transform=axC.transAxes,ha='center',va='bottom',fontsize=7.0,color='#566573')
axC.legend(frameon=False,fontsize=6.8,loc='upper right',handlelength=1.0)
axC.spines['top'].set_visible(False); axC.spines['right'].set_visible(False)

# ---------------- Panel D : rmpA2 / peg-344 integrity ----------------
axD=fig.add_subplot(gs[2,:])
r2=sorted([pct(kl[s]['rmpA2']) for s in order if pct(kl[s]['rmpA2']) is not None])
pg=sorted([pct(kl[s]['peg344'],True) for s in order if pct(kl[s]['peg344'],True) is not None])
axD.scatter(range(len(r2)),r2,s=20,color='#148F77',edgecolor='#0E6655',lw=0.4,label=f'$rmpA2$ (n={len(r2)} of 26 with a reported length)',zorder=3)
axD.scatter(range(len(pg)),pg,s=20,marker='s',color='#884EA0',edgecolor='#5B2C6F',lw=0.4,label=f'$peg$-344 (n={len(pg)})',zorder=3)
axD.axhline(90,color='#C0392B',lw=0.8,ls=(0,(4,2)))
axD.text(0.02,0.695,'90% of reference length',transform=axD.transAxes,ha='left',va='top',
         fontsize=6.3,color='#C0392B')
axD.set_xlabel('Carriers, ranked',fontsize=8); axD.set_ylabel('% of reference gene length',fontsize=8)
axD.set_ylim(35,107); axD.set_xlim(-1,max(len(r2),len(pg)))
axD.set_title('D',loc='left',fontweight='bold',fontsize=12,x=-0.055,y=1.03)
axD.text(0.5,1.03,'$rmpA2$ truncated in all 26 carriers; $peg$-344 near full length',
         transform=axD.transAxes,ha='center',va='bottom',fontsize=7.0,color='#566573')
axD.legend(frameon=False,fontsize=6.8,loc='center right',handlelength=1.0)
axD.spines['top'].set_visible(False); axD.spines['right'].set_visible(False)

for ext in ('pdf','png'):
    fig.savefig(f'{OUT}/Figure4_virulence_architecture.{ext}',dpi=400,bbox_inches='tight')
print('Figure4 written:',OUT)
print(f'  panel A rows: {len(order)} (A7 shown separately)')
print(f'  panel B: {len(keys)} ybt lineage/ICE combinations, {sum(val)} carriers')
print(f'  panel C: iuc1 n={withr[0]} with replicon / {nor[0]} without')
print(f'  panel D: rmpA2 range {min(r2):.0f}-{max(r2):.0f}%, peg-344 range {min(pg):.0f}-{max(pg):.0f}%')
