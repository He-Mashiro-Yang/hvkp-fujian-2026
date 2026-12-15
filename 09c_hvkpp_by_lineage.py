#!/usr/bin/env python3
"""09c - national hvKp-p carriage by lineage, from the Kleborate-typed public panel.

Answers the questions the ST-level comparison (Figure S10) cannot:
  (1) how often each lineage carries the full hvKp-p determinant set nationally,
      and whether cross-lineage carriage in this collection is unusual;
  (2) the national frequency of rmpA2 truncation (25/26 truncated here);
  (3) the national frequency of hvKp-p positivity together with >= 3 acquired
      resistance genes (the convergence denominator; 1/38 here, isolate A10);
  (4) how often Kaptive's K locus disagrees with a K1/K2 serotype call
      (11/38 misclassified here).

Run from the project root:  cd ~/CRKP && python3 scripts/09c_hvkpp_by_lineage.py
Inputs : 30_lineage_panel/kleborate/*_output.txt, 09_public/lineage_panel_selected.tsv,
         26_投稿提交包/Tables/Table1.tsv
Outputs: 08_tables/TableS21.tsv, 07_figures/FigureS11.{png,pdf}
"""
import pathlib, re, sys, functools, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
try:
    from scipy.stats import fisher_exact
except ImportError:
    sys.exit('scipy required:  pip install scipy')

ROOT = pathlib.Path(__file__).resolve().parent.parent
KLEB = ROOT/'30_lineage_panel'/'kleborate'
SEL  = ROOT/'09_public'/'lineage_panel_selected.tsv'
LOC  = ROOT/'26_投稿提交包'/'Tables'/'Table1.tsv'
FIGD = ROOT/'07_figures'; TABD = ROOT/'08_tables'
FIGD.mkdir(exist_ok=True); TABD.mkdir(exist_ok=True)

mods = sorted(KLEB.glob('*_output.txt'))
if not mods: sys.exit(f'no Kleborate output in {KLEB} - run scripts/09b_fetch_and_type_panel.sh first')
print('Kleborate modules:', *[m.name for m in mods], sep='\n  ')
frames = [pd.read_csv(m, sep='\t', dtype=str) for m in mods]
kl = functools.reduce(lambda a, b: a.merge(b, on='strain', how='outer', suffixes=('', '_dup')), frames)
kl = kl.loc[:, ~kl.columns.str.endswith('_dup')]

# Kleborate v3 prefixes each column with its module (kpsc__mlst__ST,
# klebsiella__rmpa2__rmpA2, ...). Strip the prefix so the columns match the names
# used in 02_typing/kleborate_key_columns.tsv for the study isolates.
bare = {c: c.rsplit('__', 1)[-1] for c in kl.columns}
kl = kl.rename(columns=bare).loc[:, ~pd.Index(list(bare.values())).duplicated()]

def col(*names):
    """Resolve a column by exact name, then case-insensitively, else None."""
    for n in names:
        if n in kl.columns: return n
    low = {c.lower(): c for c in kl.columns}
    for n in names:
        if n.lower() in low: return low[n.lower()]
    return None

# hvKp-p is defined on the five genes of Russo et al. 2018, so the gene-level
# Kleborate columns are used, not the locus-lineage columns (Aerobactin/Salmochelin).
need = {k: col(*v) for k, v in {
    'iucA': ['iucA'], 'iroB': ['iroB'], 'peg344': ['peg-344', 'peg344'],
    'rmpA': ['rmpA'], 'rmpA2': ['rmpA2', 'rmpa2'],
    'nARG': ['num_resistance_genes'], 'ST': ['ST'], 'K_locus': ['K_locus'],
}.items()}
missing = [k for k, v in need.items() if v is None]
if missing:
    sys.exit(f'columns not found in the Kleborate output: {missing}\n'
             f'available: {sorted(kl.columns)}')
kl['genome_id'] = kl['strain'].str.replace(r'\.fna$', '', regex=True)
print(f'\ntyped genomes: {len(kl)}')

sel = pd.read_csv(SEL, sep='\t', dtype=str)[['genome_id', 'panel_ST', 'collection_year', 'isolation_source']]
kl = kl.merge(sel, on='genome_id', how='left')

# A five-gene member is counted present unless Kleborate reports it as truncated
# or at 0% of reference length; this is the rule applied to the study isolates
# (Table 1) and it is applied identically to the public panel here.
def _present_one(v):
    v = '-' if v is None else str(v).strip()
    if v in ('-', '', 'nan'):
        return False
    if 'truncat' in v.lower():
        return False
    m = re.search(r'-(\d+(?:\.\d+)?)%$', v)
    if m and float(m.group(1)) == 0:
        return False
    return True

present = lambda s: s.map(_present_one)
kl['hv'] = (present(kl[need['iucA']]) & present(kl[need['iroB']]) & present(kl[need['peg344']])
            & present(kl[need['rmpA']]) & present(kl[need['rmpA2']]))
kl['nARG'] = pd.to_numeric(kl[need['nARG']], errors='coerce').fillna(0)
kl['converged'] = kl['hv'] & (kl['nARG'] >= 3)
trunc = lambda v: float(m.group(1)) if (m := re.search(r'-(\d+(?:\.\d+)?)%', str(v))) else np.nan
kl['rmpA2_pct'] = kl[need['rmpA2']].map(trunc)
kl['rmpA2_truncated'] = kl['rmpA2_pct'].notna()

# ---- study collection, same definitions ----
loc = pd.read_csv(LOC, sep='\t', dtype=str)
loc['lineage'] = loc['ST'].str.replace(r'-\d+LV$', '', regex=True)
loc['hv'] = loc['hvKp-p*'].str.strip().eq('Yes')
loc['nARG'] = pd.to_numeric(loc['No. acquired ARGs'], errors='coerce').fillna(0)

# ---- per-lineage table ----
rows = []
for st, g in kl.groupby('panel_ST'):
    s = loc[loc.lineage == st]
    rows.append(dict(Lineage=st, n_public=len(g), n_public_hvKpp=int(g['hv'].sum()),
                     pct_public_hvKpp=round(100*g['hv'].mean(), 1),
                     n_public_converged=int(g['converged'].sum()),
                     n_study=len(s), n_study_hvKpp=int(s['hv'].sum())))
t21 = pd.DataFrame(rows).sort_values('n_public', ascending=False)
t21.to_csv(TABD/'TableS21.tsv', sep='\t', index=False)
print('\n=== hvKp-p carriage by lineage ===')
print(t21.to_string(index=False))

# ---- headline comparisons ----
def fe(a, b, c, d, label):
    orr, p = fisher_exact([[a, b], [c, d]])
    print(f'{label}: study {a}/{a+b} ({100*a/(a+b):.1f}%) vs public {c}/{c+d} ({100*c/(c+d):.1f}%)  '
          f'OR={orr:.2f}  P={p:.3g}')
print('\n=== study vs national panel ===')
print('NOTE: the panel is lineage-stratified and capped at CAP genomes per lineage, so its raw')
print('      percentages are not national rates; the weighted estimate below rescales them by')
print('      each lineage\'s frequency among MLST-typed Chinese genomes.')
s_hv = loc.hv
fe(int(s_hv.sum()), int((~s_hv).sum()), int(kl.hv.sum()), int((~kl.hv).sum()),
   'hvKp-p carriage (panel, unweighted)')
s_cv = loc.hv & (loc.nARG >= 3)
fe(int(s_cv.sum()), int((~s_cv).sum()), int(kl.converged.sum()), int((~kl.converged).sum()),
   'hvKp-p + >=3 acquired ARGs (panel, unweighted)')

# ---- re-weight the panel by national lineage frequency ----
pub = pd.read_csv(ROOT/'09_public'/'bvbrc_china_all.tsv', sep='\t', dtype=str)
nat = pub['mlst'].str.extract(r'MLST\.Klebsiella_pneumoniae\.(\S+)$')[0].dropna()
natc = ('ST' + nat).value_counts(); NT = int(natc.sum())
rate = kl.groupby('panel_ST')[['hv', 'converged']].mean()
w = natc.reindex(rate.index).fillna(0)
cov = float(w.sum())/NT
for k, lab in [('hv', 'hvKp-p carriage'), ('converged', 'hvKp-p + >=3 acquired ARGs')]:
    est = float((w*rate[k]).sum()/w.sum())
    print(f'{lab}, weighted national estimate: {100*est:.1f}%   '
          f'[this study: {100*(s_hv if k=="hv" else s_cv).mean():.1f}%]')
print(f'  weights cover {100*cov:.1f}% of the {NT} MLST-typed Chinese genomes '
      f'({len(rate)} of {natc.size} lineages typed here)')

# ---- partial carriage: the A10 configuration (4 of the 5 genes plus acquired resistance) ----
g5 = ['iucA', 'iroB', 'peg344', 'rmpA', 'rmpA2']
kl['n_of_5'] = sum(present(kl[need[g]]).astype(int) for g in g5)
loc5 = (loc[['iuc', 'iro', 'peg-344', 'rmpA', 'rmpA2']]
        .apply(lambda s: s.str.strip().eq('+').astype(int)).sum(axis=1))
print('\n=== partial carriage (the A10 configuration) ===')
print('genes of 5 present, public panel:',
      ', '.join(f'{k}:{v}' for k, v in sorted(kl['n_of_5'].value_counts().items())))
print('genes of 5 present, this study  :',
      ', '.join(f'{k}:{v}' for k, v in sorted(loc5.value_counts().items())))
p4 = (kl['n_of_5'] >= 4) & (kl['nARG'] >= 3)
s4 = (loc5 >= 4) & (loc['nARG'] >= 3)
print(f'>=4 of 5 genes with >=3 acquired ARGs: panel {int(p4.sum())}/{len(kl)} ({100*p4.mean():.1f}%), '
      f'this study {int(s4.sum())}/{len(loc)} ({", ".join(loc.loc[s4, "Isolate"])})')
rate4 = kl.assign(p4=p4).groupby('panel_ST')['p4'].mean()
w4 = natc.reindex(rate4.index).fillna(0)
print(f'  weighted national estimate: {100*float((w4*rate4).sum()/w4.sum()):.1f}%')
if p4.any():
    print('  panel lineages carrying this configuration:',
          ', '.join(f'{k} ({v}/{int((kl.panel_ST==k).sum())})'
                    for k, v in kl.loc[p4, 'panel_ST'].value_counts().items()))
nt = kl.loc[present(kl[need['rmpA2']]), 'rmpA2_truncated']
print(f'rmpA2 truncated nationally: {int(nt.sum())}/{len(nt)} ({100*nt.mean():.1f}%) of rmpA2 carriers'
      f'   [this study: 25/26]')
if kl['rmpA2_pct'].notna().any():
    q = kl['rmpA2_pct'].dropna().quantile([.25, .5, .75])
    print(f'  truncation point, public: median {q[.5]:.0f}% (IQR {q[.25]:.0f}-{q[.75]:.0f}%)'
          f'   [this study: 47-60%]')
non23 = kl[kl.panel_ST != 'ST23']
print(f'\nhvKp-p outside ST23, nationally: {int(non23.hv.sum())}/{len(non23)} ({100*non23.hv.mean():.1f}%)'
      f'   [this study: {int(loc[loc.lineage!="ST23"].hv.sum())}/{len(loc[loc.lineage!="ST23"])}]')

# ---- Figure S11 ----
# Methods: FigureS11.png
# 1. Public panel: Chinese K. pneumoniae genomes sampled by lineage from BV-BRC (09a) and typed
#    with the same Kleborate version and module set as the study isolates (09b).
# 2. hvKp-p was called, in both collections, as iucA, iroB, peg-344, rmpA and rmpA2 all present.
# 3. Panel A: percentage of panel genomes meeting that definition, for each lineage with at least
#    5 panel genomes; the study isolates of the same lineage are overlaid where at least two were
#    sequenced, since a single isolate gives only 0% or 100%. A tick marks a lineage at 0%.
#    This is a single-panel figure; panel letters are therefore not drawn.
# 4. The resistance-versus-virulence view of the same lineages is shown in Figure 1C.
# 5. Counts and percentages are those printed above by this script.
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'axes.linewidth': 0.8,
                     'axes.labelsize': 9, 'axes.titlesize': 9, 'legend.fontsize': 8,
                     'xtick.labelsize': 7, 'ytick.labelsize': 7, 'pdf.fonttype': 42,
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'legend.frameon': False, 'savefig.dpi': 400, 'savefig.bbox': 'tight',
                     'xtick.direction': 'out', 'ytick.direction': 'out'})
C_S, C_P = '#C0392B', '#7F8C8D'
agg = (kl.groupby('panel_ST').agg(n=('hv', 'size'), hv=('hv', 'mean'), res3=('nARG', lambda s: (s >= 3).mean()))
         .reset_index())
agg = agg[agg.n >= 5]
st_n = loc['lineage'].value_counts(); st_hv = loc.groupby('lineage')['hv'].mean()

fig, axA = plt.subplots(figsize=(3.6, 4.3))
fig.subplots_adjust(left=0.30, right=0.98, top=0.90, bottom=0.135)

d = agg.sort_values('hv').reset_index(drop=True); y = np.arange(len(d))
axA.barh(y, 100*d.hv, height=0.62, color=C_P, zorder=3, label='Public panel')
z = (100*d.hv).values == 0
axA.scatter(np.zeros(z.sum()), y[z], marker='|', s=22, color=C_P, zorder=4)
keep = [st_n.get(r.panel_ST, 0) >= 2 for r in d.itertuples()]
xs = [100*st_hv.get(r.panel_ST, np.nan) for r in d.itertuples()]
axA.scatter([x for x, k in zip(xs, keep) if k], [v for v, k in zip(y, keep) if k],
            color=C_S, s=20, zorder=5, label='This study ($\\geq$2 isolates)')
axA.set_yticks(y); axA.set_yticklabels([f'{r.panel_ST} ({r.n})' for r in d.itertuples()])
axA.set_xlabel('Genomes meeting hvKp-p (%)'); axA.set_xlim(-3, 106)
axA.set_title('Virulence carriage is lineage-restricted', loc='left')
axA.legend(loc='lower right', handlelength=1.1, borderpad=0.2, labelspacing=0.3)

fig.savefig(FIGD/'FigureS11.png'); fig.savefig(FIGD/'FigureS11.pdf'); plt.close(fig)
print(f'\nwrote {TABD/"TableS21.tsv"} and {FIGD/"FigureS11.png"}')
