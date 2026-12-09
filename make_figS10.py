#!/usr/bin/env python3
"""Figure S10 + Table S20 - lineage composition of the study collection vs public Chinese genomes.

Run from the project root:  cd ~/CRKP && python3 scripts/make_figS10.py
Inputs : 09_public/bvbrc_china_all.tsv, submission_package/Tables/Table1.tsv
Outputs: 07_figures/FigureS10.{png,pdf}, 08_tables/TableS20.tsv
"""
import os, pathlib, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = pathlib.Path(__file__).resolve().parent.parent
PUB  = ROOT / '09_public' / 'bvbrc_china_all.tsv'
LOC  = ROOT / 'submission_package' / 'Tables' / 'Table1.tsv'
FIGD = ROOT / '07_figures'; TABD = ROOT / '08_tables'
FIGD.mkdir(exist_ok=True); TABD.mkdir(exist_ok=True)

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.linewidth':0.8,
                     'axes.labelsize':9,'axes.titlesize':9,'legend.fontsize':8,
                     'xtick.labelsize':7,'ytick.labelsize':7,'pdf.fonttype':42,
                     'axes.spines.top':False,'axes.spines.right':False,
                     'legend.frameon':False,'savefig.dpi':400,'savefig.bbox':'tight',
                     'xtick.direction':'out','ytick.direction':'out'})

pub = pd.read_csv(PUB, sep='\t', dtype=str)
loc = pd.read_csv(LOC, sep='\t', dtype=str)
pub['ST_raw'] = pub['mlst'].str.extract(r'MLST\.Klebsiella_pneumoniae\.(\S+)$')[0]
pt  = pub[pub['ST_raw'].notna()]; N = len(pt); nat = pt['ST_raw'].value_counts()
loc['lineage'] = loc['ST'].str.replace(r'-\d+LV$', '', regex=True)   # merge SLVs, as Figure 1A
loc['hv'] = loc['hvKp-p*'].str.strip().eq('Yes')
ours = loc['lineage'].value_counts(); NL = len(loc)
hv_lin = set(loc.loc[loc['hv'], 'lineage'])
print(f'public China records {len(pub)}, MLST-typed {N} ({100*N/len(pub):.1f}%); study {NL} isolates, {len(ours)} lineages')

rows = []
for L in ours.index:
    c = int(nat.get(L.replace('ST', ''), 0))
    rows.append(dict(Lineage=L, n_study=int(ours[L]), pct_study=round(100*ours[L]/NL, 1),
                     n_hvKpp_study=int(loc[(loc.lineage == L) & loc.hv].shape[0]),
                     n_public_China=c, pct_public_China=round(100*c/N, 2),
                     rank_public_China=int((nat > c).sum()+1) if c else '',
                     hvKpp_in_study='Yes' if L in hv_lin else 'No'))
for st in ['11', '15']:
    c = int(nat.get(st, 0))
    rows.append(dict(Lineage='ST'+st, n_study=0, pct_study=0.0, n_hvKpp_study=0,
                     n_public_China=c, pct_public_China=round(100*c/N, 2),
                     rank_public_China=int((nat > c).sum()+1), hvKpp_in_study='Not detected'))
ts20 = pd.DataFrame(rows)
ts20.to_csv(TABD/'TableS20.tsv', sep='\t', index=False)

# Methods: FigureS10.png
# 1. Public comparison set: all Chinese K. pneumoniae genome records in BV-BRC; the records
#    carrying an MLST assignment were used, so percentages are of sequenced genomes, not of
#    circulating isolates, and the set is biased toward carbapenem-resistant outbreak sequencing.
# 2. Study lineages: single-locus variants merged into the parent ST, as in Figure 1A.
# 3. Panel A: percentage of genomes per study lineage in each collection, plus ST11 and ST15,
#    the two most frequent public lineages, not detected here. An asterisk marks a lineage
#    containing at least one hvKp-p-positive isolate.
# 4. Panel B: cumulative share of genomes against lineage rank, each collection ordered from
#    its most to its least frequent lineage.
C_STUDY, C_PUB = '#C0392B', '#7F8C8D'
fig = plt.figure(figsize=(7.05, 4.6))
gs  = fig.add_gridspec(1, 2, width_ratios=[1.45, 1], wspace=0.44,
                       left=0.15, right=0.99, top=0.90, bottom=0.125)
axA, axB = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])

d = ts20.copy(); d['_k'] = d['n_study']*1000 + d['n_public_China']
d = d.sort_values('_k').reset_index(drop=True)
y = np.arange(len(d)); h = 0.38
axA.barh(y+h/2, d['pct_study'], height=h, color=C_STUDY, label=f'This study (n={NL})', zorder=3)
axA.barh(y-h/2, d['pct_public_China'], height=h, color=C_PUB,
         label=f'Public Chinese genomes (n={N:,})', zorder=3)
axA.set_yticks(y)
axA.set_yticklabels([f'{r.Lineage}*' if r.hvKpp_in_study == 'Yes' else r.Lineage for r in d.itertuples()])
for t, r in zip(axA.get_yticklabels(), d.itertuples()):
    if r.n_study == 0: t.set_color(C_PUB)
axA.set_xlabel('Genomes assigned to the lineage (%)')
axA.set_title('A lineage-diverse collection without ST11', loc='left')
axA.set_xlim(0, 58); axA.margins(y=0.02)
for lin, col, off in [('ST11', C_PUB, -h/2), ('ST23', C_STUDY, h/2)]:
    i = int(d.index[d.Lineage.eq(lin)][0])
    v = d.loc[i, 'pct_public_China'] if lin == 'ST11' else d.loc[i, 'pct_study']
    axA.annotate(f'{v:.1f}', (v, y[i]+off), xytext=(3, 0), textcoords='offset points',
                 va='center', fontsize=7, color=col)
axA.legend(loc='center right', bbox_to_anchor=(1.0, 0.62), handlelength=1.1,
           borderpad=0.2, labelspacing=0.35)
axA.text(-0.30, 1.02, 'A', transform=axA.transAxes, fontsize=10, fontweight='bold', va='bottom')

def cum(v):
    s = np.sort(np.asarray(v, float))[::-1]
    return np.arange(1, len(s)+1), 100*np.cumsum(s)/s.sum()
for v, c, lab in [(ours.values, C_STUDY, 'This study'), (nat.values, C_PUB, 'Public Chinese genomes')]:
    r, cc = cum(v); axB.plot(r, cc, color=c, lw=1.4, marker='o', ms=2.6, label=lab, zorder=3)
axB.axhline(50, color='#BDC3C7', lw=0.7, ls='--', zorder=1)
axB.annotate('50% of genomes', (len(nat), 50), xytext=(-2, 3), textcoords='offset points',
             ha='right', va='bottom', fontsize=7, color=C_PUB)
axB.set_xscale('log'); axB.set_xlim(0.9, len(nat)*1.35); axB.set_ylim(0, 103)
axB.set_xlabel('Lineage rank (most to least frequent)')
axB.set_ylabel('Cumulative share of genomes (%)')
axB.set_title('No lineage dominates the collection', loc='left')
axB.legend(loc='lower right', handlelength=1.1, borderpad=0.2, labelspacing=0.35)
axB.text(-0.26, 1.02, 'B', transform=axB.transAxes, fontsize=10, fontweight='bold', va='bottom')

fig.savefig(FIGD/'FigureS10.png'); fig.savefig(FIGD/'FigureS10.pdf'); plt.close(fig)
print('wrote', FIGD/'FigureS10.png', 'and', TABD/'TableS20.tsv')
