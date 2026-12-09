#!/usr/bin/env python3
"""09a - choose a lineage-stratified panel of public Chinese genomes for Kleborate typing.

Purpose: the national comparison in Figure S10 is ST-level only. To ask how often each
lineage carries the hvKp-p determinants nationally, the genomes themselves are needed.
This script selects which to download; 09b downloads and types them.

Run from the project root:  cd ~/CRKP && python3 scripts/09a_select_lineage_panel.py
Input : 09_public/bvbrc_china_all.tsv   (produced by scripts/06a_fetch_metadata.sh China)
Output: 09_public/lineage_panel_ids.txt, 09_public/lineage_panel_selected.tsv

Selection rules (edit CAP / TOP_N / the QC constants to change the download size):
  * quality filter sized for gene detection, not for tree building: contigs <= 500,
    N50 >= 20 kb, CheckM completeness >= 95%, contamination <= 5%. The stricter filter
    used for the ST23 context phylogeny (<=200 contigs, N50 >=50 kb, completeness >=98%)
    is unnecessary here and discards about three quarters of the typed records; Kleborate
    calls virulence loci reliably on more fragmented drafts.
  * lineages taken: the 20 study lineages, plus the TOP_N most frequent national lineages
  * up to CAP genomes per lineage, sampled with a fixed seed for reproducibility
"""
import pathlib, sys, pandas as pd, numpy as np

CAP, TOP_N, SEED = 50, 20, 20261207
MAX_CONTIGS, MIN_N50, MIN_COMPLETE, MAX_CONTAM = 500, 20000, 95, 5
ROOT = pathlib.Path(__file__).resolve().parent.parent
PUB  = ROOT/'09_public'/'bvbrc_china_all.tsv'
LOC  = ROOT/'submission_package'/'Tables'/'Table1.tsv'
OUT  = ROOT/'09_public'

pub = pd.read_csv(PUB, sep='\t', dtype=str)
loc = pd.read_csv(LOC, sep='\t', dtype=str)
pub['ST'] = pub['mlst'].str.extract(r'MLST\.Klebsiella_pneumoniae\.(\S+)$')[0]
num = lambda s: pd.to_numeric(pub[s], errors='coerce')
# CheckM fields are absent from many BV-BRC records; a missing value is not a failure,
# so those two criteria are applied only where a value exists.
ok_if_missing = lambda col, test: num(col).isna() | test(num(col))
q = (pub['ST'].notna() & (num('contigs') <= MAX_CONTIGS) & (num('contig_n50') >= MIN_N50)
     & ok_if_missing('checkm_completeness', lambda v: v >= MIN_COMPLETE)
     & ok_if_missing('checkm_contamination', lambda v: v <= MAX_CONTAM))
qc = pub[q].copy()
print(f'MLST-typed {pub["ST"].notna().sum()}, passing quality filter {len(qc)}')

study = set(loc['ST'].str.replace(r'-\d+LV$', '', regex=True).str.replace('ST', '', regex=False))
top   = list(qc['ST'].value_counts().head(TOP_N).index)
want  = sorted(study | set(top), key=lambda s: (len(s), s))
print(f'lineages wanted: {len(want)}  ({len(study)} study + top {TOP_N} national, overlapping)')

rng = np.random.default_rng(SEED); keep = []
for st in want:
    sub = qc[qc['ST'] == st]
    if sub.empty:
        print(f'  ST{st}: no quality-passing public genome'); continue
    take = sub if len(sub) <= CAP else sub.iloc[rng.choice(len(sub), CAP, replace=False)]
    keep.append(take.assign(panel_ST='ST'+st))
    print(f'  ST{st}: {len(take)} of {len(sub)}')
sel = pd.concat(keep).drop_duplicates('genome_id')
sel.to_csv(OUT/'lineage_panel_selected.tsv', sep='\t', index=False)
sel['genome_id'].to_csv(OUT/'lineage_panel_ids.txt', index=False, header=False)
gb = pd.to_numeric(sel['genome_length'], errors='coerce').sum()/1e9
print(f'\nselected {len(sel)} genomes across {sel["panel_ST"].nunique()} lineages '
      f'(~{gb:.1f} GB to download)\nwrote {OUT/"lineage_panel_ids.txt"}')
print('next: bash scripts/09b_fetch_and_type_panel.sh')
