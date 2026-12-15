#!/usr/bin/env python3
"""Figure 1 - population structure overview and national context (4 panels)."""
import csv, re, collections, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

P='.'; OUT=os.path.join(P,'07_figures'); os.makedirs(OUT,exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.linewidth':0.8,
                     'xtick.major.width':0.8,'ytick.major.width':0.8,'pdf.fonttype':42})

kl={r['strain']:r for r in csv.DictReader(
    open(os.path.join(P,'02_typing','kleborate_key_columns.tsv')),delimiter='\t')}
S=lambda f: re.sub(r'\.fasta$','',f.split('/')[-1])
rf=collections.defaultdict(set)
for r in csv.DictReader(open(os.path.join(P,'02_typing','resfinder.tsv')),delimiter='\t'):
    rf[S(r['#FILE'])].add(r['GENE'])
INTR=re.compile(r'^(OqxA|OqxB|fosA|blaSHV|blaOKP)')
strains=sorted(kl)
st  ={s:kl[s]['ST'].split('-')[0] for s in strains}
klo ={s:kl[s]['K_locus'] for s in strains}
vs  ={s:int(kl[s]['virulence_score']) for s in strains}
amr ={s:len([g for g in rf[s] if not INTR.match(g)]) for s in strains}

RED,BLUE,GREY='#C0392B','#2874A6','#AEB6BF'
# Sized for a 180 mm (7.2 in) journal column so the point sizes below are what the reader sees.
fig=plt.figure(figsize=(7.2,8.4))
_gs=fig.add_gridspec(2,3,height_ratios=[1.0,0.95],hspace=0.62,wspace=0.46)
axA=fig.add_subplot(_gs[0,0]); axB=fig.add_subplot(_gs[0,1]); axE=fig.add_subplot(_gs[0,2])
axD=fig.add_subplot(_gs[1,:])                               # virulence vs resistance, full width
axC=axD.inset_axes([0,1.015,1,0.20],sharex=axD)             # marginal score histogram on top

# --- A) ST distribution, split by hvKp-p status ---
t1={r['Isolate']:r for r in csv.DictReader(open(os.path.join(P,'submission_package','Tables','Table1.tsv')),delimiter='\t')}
HVP={s_:(t1[s_]['hvKp-p*']=='Yes') for s_ in strains}
c=collections.Counter(st.values()); items=c.most_common()
names=[k for k,_ in items]; vals=[v for _,v in items]
hvc=[sum(1 for s_ in strains if st[s_]==k and HVP[s_]) for k in names]
noc=[v-h for v,h in zip(vals,hvc)]
y=list(range(len(names)))[::-1]
axA.barh(y,hvc,color=RED,height=0.72,edgecolor='none',label='hvKp-p positive')
axA.barh(y,noc,left=hvc,color='#D5DBDB',height=0.72,edgecolor='none',label='hvKp-p negative')
axA.set_yticks(y); axA.set_yticklabels(names,fontsize=7.5)
axA.set_xlabel('No. of isolates')
axA.set_title('A   Sequence types and\n     hvKp-p carriage',loc='left',fontweight='bold',fontsize=10)
for yi,v in zip(y,vals): axA.text(v+0.25,yi,str(v),va='center',fontsize=7)
axA.set_xlim(0,max(vals)*1.18); axA.spines[['top','right']].set_visible(False)
nlin=len({k for k,h in zip(names,hvc) if h})
axA.text(0.985,0.30,f'{sum(hvc)} hvKp-p isolates\nin {nlin} distinct lineages',transform=axA.transAxes,
         ha='right',va='bottom',fontsize=6.8,color=RED)
axA.legend(fontsize=6.6,frameon=False,loc='lower right',bbox_to_anchor=(1.0,0.50),handlelength=1.0)

# --- B) K locus, split by hvKp-p status ---
c=collections.Counter(klo.values()); items=c.most_common()
names=[k for k,_ in items]; vals=[v for _,v in items]
hvk=[sum(1 for s_ in strains if klo[s_]==k and HVP[s_]) for k in names]
nok=[v-h for v,h in zip(vals,hvk)]
y=list(range(len(names)))[::-1]
axB.barh(y,hvk,color=RED,height=0.72,edgecolor='none')
axB.barh(y,nok,left=hvk,color='#D5DBDB',height=0.72,edgecolor='none')
axB.set_yticks(y)
_lb=axB.set_yticklabels(names,fontsize=7.5)
for _t,_k in zip(_lb,names):
    if _k in ('KL1','KL2'): _t.set_fontweight('bold')
axB.set_xlabel('No. of isolates')
axB.set_title('B   Capsular (K) loci and\n     hvKp-p carriage',loc='left',fontweight='bold',fontsize=10)
for yi,v in zip(y,vals): axB.text(v+0.25,yi,str(v),va='center',fontsize=7)
axB.set_xlim(0,max(vals)*1.18); axB.spines[['top','right']].set_visible(False)
_out=sum(1 for s_ in strains if HVP[s_] and klo[s_] not in ('KL1','KL2'))
_in=sum(1 for s_ in strains if not HVP[s_] and klo[s_] in ('KL1','KL2'))
# The counts of hvKp-p isolates outside KL1/KL2, and of KL1/KL2 isolates that are
# hvKp-p negative, are given in the caption; at this panel width an in-figure note
# collides with the bars, so only the key to the bold labels is kept here.
axB.text(0.985,0.06,'KL1/KL2 shown in bold',transform=axB.transAxes,ha='right',va='bottom',
         fontsize=6.4,color='#566573')

# --- C) virulence score ---
c=collections.Counter(vs.values()); ks=sorted(c)
grad={0:'#F2F3F4',1:'#FCF3CF',3:'#F9E79F',4:'#F5B041',5:'#C0392B'}
axC.bar(ks,[c[k] for k in ks],color=[grad[k] for k in ks],
        edgecolor='#555555',linewidth=0.6,width=0.46)
for i,k in enumerate(ks):
    axC.text(k,c[k]+0.8,f'{c[k]} ({c[k]/len(strains)*100:.0f}%)',ha='center',fontsize=6.4)
axC.set_ylim(0,max(c.values())*1.42)
axC.set_yticks([])                                   # counts are printed on the bars
axC.tick_params(axis='x',labelbottom=False,length=0)
axC.spines[['top','right','bottom','left']].set_visible(False)
axC.set_title('D   Virulence score and acquired resistance',
              loc='left',fontweight='bold',fontsize=10,pad=6)

# --- D) virulence vs resistance ---
import random; random.seed(0)
for s in strains:
    hv = st[s] in ('ST23','ST65')
    axD.scatter(vs[s]+random.uniform(-0.13,0.13), amr[s]+random.uniform(-0.25,0.25),
                s=42, c=RED if hv else BLUE, alpha=0.8,
                edgecolors='white', linewidths=0.6, zorder=3)
for s in strains:
    if amr[s]>=5 or (vs[s]>=4 and amr[s]>=2):
        axD.annotate(s,(vs[s],amr[s]),textcoords='offset points',xytext=(7,3),fontsize=6.5,color='#333333')
axD.set_xlabel('Kleborate virulence score'); axD.set_ylabel('No. of acquired AMR genes')
axD.set_xlim(-0.6,5.6); axD.set_xticks([0,1,2,3,4,5]); axD.set_ylim(-1.3,25.5); axD.set_yticks([0,5,10,15,20])
axD.spines[['top','right']].set_visible(False); axD.grid(axis='y',ls=':',lw=0.5,alpha=0.5,zorder=0)
axD.legend(handles=[Line2D([],[],marker='o',ls='',color=RED,label='ST23 / ST65'),
                    Line2D([],[],marker='o',ls='',color=BLUE,label='Other STs')],
           fontsize=6.5,frameon=False,loc='upper right')

# --- E) national context: where this collection sits ---
import csv as _csv, math as _math
_PN=os.path.join(P,'30_lineage_panel','kleborate','general__contig_stats_output.txt')
_SEL=os.path.join(P,'09_public','lineage_panel_selected.tsv')
_NAT=os.path.join(P,'09_public','bvbrc_china_all.tsv')
_lin={r['genome_id']:r['panel_ST'] for r in _csv.DictReader(open(_SEL),delimiter='\t')}
_rows=list(_csv.DictReader(open(_PN),delimiter='\t'))
_bare=lambda c: c.rsplit('__',1)[-1]
_G5=['iucA','iroB','peg-344','rmpA','rmpA2']
_key={_bare(c):c for c in _rows[0]} if _rows else {}
_pres=lambda v: v not in (None,'','-')
_agg=collections.defaultdict(lambda:[0,0,0])          # n, hv, res3
for r in _rows:
    g=re.sub(r'\.fna$','',r['strain']); L=_lin.get(g)
    if not L: continue
    hv=all(_pres(r.get(_key.get(x,''),'-').strip()) for x in _G5)
    try: nres=float(r.get(_key.get('num_resistance_genes',''),'0') or 0)
    except ValueError: nres=0.0
    a=_agg[L]; a[0]+=1; a[1]+=hv; a[2]+=(nres>=3)
_natc=collections.Counter()
for r in _csv.DictReader(open(_NAT),delimiter='\t'):
    m=re.search(r'MLST\.Klebsiella_pneumoniae\.(\S+)$', r.get('mlst') or '')
    if m: _natc['ST'+m.group(1)]+=1
_NT=sum(_natc.values())
_pts=[(L,n,100*h/n,100*rr/n) for L,(n,h,rr) in _agg.items() if n>=5]
for L,n,yv,xv in _pts:
    _sh=100*_natc.get(L,0)/_NT
    axE.scatter(xv,yv,s=18+_math.sqrt(_sh)*26,color='#7F8C8D',alpha=0.75,
                edgecolors='white',linewidths=0.5,zorder=3)
_lab={'ST218':(-7,7),'ST23':(7,-1),'ST65':(7,-2),'ST15':(2,9),'ST37':(-7,5),'ST29':(7,-3),'ST11':(7,-9)}
for L,n,yv,xv in _pts:
    if L in _lab:
        dx,dy=_lab[L]
        axE.annotate(L,(xv,yv),xytext=(dx,dy),textcoords='offset points',fontsize=6.6,
                     color='#5D6D7E',ha='left' if dx>0 else 'right')
_sx=100*sum(1 for s_ in strains if amr[s_]>=3)/len(strains)
_sy=100*sum(1 for s_ in strains if HVP[s_])/len(strains)
axE.scatter([_sx],[_sy],marker='*',s=200,color=RED,zorder=5,edgecolors='white',linewidths=0.6)
axE.annotate('This study',(_sx,_sy),xytext=(9,-3),textcoords='offset points',
             fontsize=6.8,color=RED,fontweight='bold')
axE.set_xlabel('$\\geq$3 AMR genes (%)')
axE.set_ylabel('hvKp-p (%)')
axE.set_xlim(-8,118); axE.set_ylim(-10,114)
axE.spines[['top','right']].set_visible(False)
axE.set_title('C   National context,\n     by lineage',
              loc='left',fontweight='bold',fontsize=10)

for ext in ('pdf','png'):
    fig.savefig(os.path.join(OUT,f'Figure1_population_overview.{ext}'),dpi=400,bbox_inches='tight')
print('wrote: 07_figures/Figure1_population_overview.pdf / .png')
