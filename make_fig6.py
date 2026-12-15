#!/usr/bin/env python3
"""Figure 6 - national (China) context phylogeny of ST23 K. pneumoniae."""
import csv, os, sys, re, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.gridspec import GridSpec
import treeutil as T

P='.'; OUT=f'{P}/07_figures'; os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,
                     'axes.linewidth':0.8,'pdf.fonttype':42})

# ---------- metadata ----------
REG=[('Heilongjiang|Jilin|Liaoning|Shenyang|Dalian|Harbin|Changchun','Northeast China','#148F77'),
     ('Beijing|Hebei|Tianjin|Tangshan|Shanxi|Shannxi|Shanaxi|Inner|Ordos|Tsinghua','North China','#2874A6'),
     ('Zhejiang|Hangzhou|Wenzhou|Huzhou|Ningbo|Shanghai|Jiangsu|JiangSu|Nanjing|Suzhou|Anhui|Fujian|Fuzhou|fuzhou|Xiamen|Jiangxi|Nanchang|Jinhua|Shandong|Qingdao|Yantai|Jinan','East China','#239B56'),
     ('Hunan|Hengyang|Changsha|Hubei|Wuhan|Henan|Guangdong|Guangzhou|Shenzhen|Guangxi|Hainan|Zhanjiang','Central/South China','#B9770E'),
     ('Sichuan|SiChuan|Chengdu|Chongqing|Luzhou|Yunnan|Guizhou|Shaanxi|Xian|Gansu|Xinjiang|Qinghai|Ningxia|Tibet','West China','#7D3C98')]
def region(s):
    for pat,lab,_ in REG:
        if re.search(pat, s, re.I): return lab
    return 'Not specified'
RCOL={lab:c for _,lab,c in REG}; RCOL['Not specified']='#D5D8DC'
RORDER=['East China','North China','Central/South China','Northeast China','West China','Not specified']

meta={}
with open(f'{P}/09_public/china_ST23_selected.tsv') as fh:
    for r in csv.DictReader((l.replace('\r','') for l in fh), delimiter='\t'):
        meta[r['genome_id']]={'reg':region(r['geographic_location'] or ''),
                              'yr':r['collection_year'] or ''}

# ---------- tree ----------
root=T.midpoint_root(T.parse(open(f'{P}/10_context_china/parsnp_out/parsnp.tree').read().strip()))
adj=T._adjacency(root)
par={}
def walk(n,p=None):
    par[id(n)]=p
    for c in n.children: walk(c,n)
walk(root)
def leaves(n):
    o=[]
    def r(x):
        if not x.children: o.append(x)
        else:
            for c in x.children: r(c)
    r(n); return o
alltips=T._leaves(root)
clean=lambda s: s.replace('.fna','').replace('.fasta.ref','')
loc13=[t for t in alltips if t.name.startswith('LOCAL') and 'A53' not in t.name]
def chain(n):
    o=[];c=n
    while c is not None: o.append(c); c=par[id(c)]
    return o
cur=chain(loc13[0])
for t in loc13[1:]:
    s={id(x) for x in chain(t)}
    cur=[x for x in cur if id(x) in s]
mrca=cur[0]

pos,tips=T.layout(mrca)
order=[clean(t.name) for t in tips]; n=len(order)

# ---------- nearest-neighbour distances ----------
rows=[]
for a in sorted([t for t in alltips if t.name.startswith('LOCAL')], key=lambda x:clean(x.name)):
    d=T._dists(a,adj)
    ds=sorted((v[0],clean(v[1].name)) for v in d.values() if not v[1].children and v[1] is not a)
    dp=next(x for x in ds if not x[1].startswith('LOCAL'))
    dl=next(x for x in ds if x[1].startswith('LOCAL'))
    rows.append((clean(a.name).replace('LOCAL_',''), dp[0], dp[1], dl[0]))
rows.sort(key=lambda r: r[1])

# ---------- canvas ----------
fig=plt.figure(figsize=(7.2,9.2))
gs=GridSpec(2,1, height_ratios=[1,0.22], hspace=0.14,
            left=0.055, right=0.985, top=0.975, bottom=0.055)

# ===== Panel A: tree =====
ax=fig.add_subplot(gs[0]); ax.axis('off')
G=lambda nd: pos[id(nd)]
xmax=max(G(t)[0] for t in tips)
def draw(nd):
    x0,y0=G(nd)
    for c in nd.children:
        x1,y1=G(c)
        isloc = (not c.children) and c.name.startswith('LOCAL')
        col='#C0392B' if isloc else '#95A5A6'
        lw=1.2 if isloc else 0.35
        z=5 if isloc else 2
        ax.plot([x0,x0],[y0,y1],color='#95A5A6',lw=0.35,zorder=1,solid_capstyle='butt')
        ax.plot([x0,x1],[y1,y1],color=col,lw=lw,zorder=z,solid_capstyle='butt')
        draw(c)
import sys as _s; _s.setrecursionlimit(20000)
draw(mrca)

strip_x=xmax*1.04; strip_w=xmax*0.022
locpts=[]
for t in tips:
    x,y=G(t); nm=clean(t.name)
    if nm.startswith('LOCAL'):
        col='#C0392B'
        ax.plot([x],[y],'o',ms=3.4,mfc='#C0392B',mec='white',mew=0.4,zorder=6)
        locpts.append([y,y,nm.replace('LOCAL_','')])
    else:
        col=RCOL[meta.get(nm,{}).get('reg','Not specified')]
    ax.add_patch(Rectangle((strip_x,y-0.5),strip_w,1.0,fc=col,ec='none',zorder=4))

# de-overlap label y positions (min gap in tip units)
GAP=7.0
locpts.sort(key=lambda r:r[0])
for i in range(1,len(locpts)):
    if locpts[i][1]-locpts[i-1][1] < GAP:
        locpts[i][1]=locpts[i-1][1]+GAP
shift=max(0.0, locpts[-1][1]-(n-1))
for r in locpts: r[1]-=shift
for i in range(len(locpts)-2,-1,-1):
    if locpts[i+1][1]-locpts[i][1] < GAP:
        locpts[i][1]=locpts[i+1][1]-GAP
lx=strip_x+strip_w*2.2
for y0,y1,lab in locpts:
    ax.plot([strip_x+strip_w*1.05,lx-xmax*0.004],[y0,y1],color='#C0392B',lw=0.5,zorder=5)
    ax.text(lx,y1,lab,va='center',ha='left',fontsize=6.6,color='#C0392B',fontweight='bold')

# scale bar
sb=0.002
ax.plot([0,sb],[-7,-7],color='black',lw=1.0)
ax.text(sb/2,-11,f'{sb}  substitutions/site',ha='center',va='top',fontsize=6.5)
ax.set_xlim(-xmax*0.02, xmax*1.20); ax.set_ylim(-14, n+2)
ax.text(0,n+1,'A',fontsize=12,fontweight='bold',va='bottom',ha='left')
ax.text(xmax*0.06,n+1,
        f'National ST23 context: {n-13} public Chinese genomes + 13 study isolates',
        fontsize=8,va='bottom',ha='left')
leg=[Line2D([],[],marker='s',ls='',ms=5.5,mfc=RCOL[r],mec='none',label=r) for r in RORDER]
leg.append(Line2D([],[],marker='o',ls='',ms=5,mfc='#C0392B',mec='white',mew=0.4,label='This study'))
ax.legend(handles=leg,loc='center left',bbox_to_anchor=(0.46,0.12),frameon=False,
          fontsize=6.8,handletextpad=0.35,labelspacing=0.32,title='Province of origin',
          title_fontsize=7.2,alignment='left')

# ===== Panel B: nearest-neighbour distances =====
ax2=fig.add_subplot(gs[1])
ys=range(len(rows))[::-1]
labels=[('A53 (ST1265)' if r[0]=='A53' else r[0]) for r in rows]
for y,(nm,dp,pn,dl) in zip(ys,rows):
    ax2.plot([dp,dl],[y,y],color='#D5D8DC',lw=1.0,zorder=1)
    ax2.plot([dp],[y],'o',ms=4.6,mfc='#2874A6',mec='white',mew=0.5,zorder=3)
    ax2.plot([dl],[y],'o',ms=4.6,mfc='#C0392B',mec='white',mew=0.5,zorder=3)
ax2.set_yticks(list(ys)); ax2.set_yticklabels(labels,fontsize=6.8)
# A53 is ST1265, not ST23: set it off from the 13 ST23-group isolates, as A7 is in Figure 3A
_i53=[i for i,r in enumerate(rows) if r[0]=='A53']
if _i53:
    _y53=list(ys)[_i53[0]]
    ax2.axhline(_y53+0.5,color='#34495E',lw=0.7,ls=(0,(4,2)),zorder=0)
ax2.set_xscale('log')
ax2.set_xlabel('Patristic distance to nearest neighbour (substitutions/site, log scale)',fontsize=7.5)
ax2.tick_params(axis='x',labelsize=7)
for s in ('top','right'): ax2.spines[s].set_visible(False)
ax2.grid(axis='x',ls=':',lw=0.5,color='#D5D8DC',zorder=0)
ax2.set_axisbelow(True)
ax2.legend(handles=[Line2D([],[],marker='o',ls='',ms=4.6,mfc='#2874A6',mec='white',label='Nearest public Chinese genome'),
                    Line2D([],[],marker='o',ls='',ms=4.6,mfc='#C0392B',mec='white',label='Nearest other study isolate')],
           loc='upper right',frameon=False,fontsize=6.8,handletextpad=0.35,labelspacing=0.3)
ax2.text(-0.055,1.0,'B',transform=ax2.transAxes,fontsize=12,fontweight='bold',va='bottom',ha='left')

fig.savefig(f'{OUT}/Figure6_national_ST23_context.pdf',bbox_inches='tight')
fig.savefig(f'{OUT}/Figure6_national_ST23_context.png',dpi=400,bbox_inches='tight')
print('OK  tips in panel A:',n,' local:',sum(1 for o in order if o.startswith('LOCAL')))
