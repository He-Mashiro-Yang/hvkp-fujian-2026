#!/usr/bin/env python3
"""63 - national convergence estimate: an aerobactin locus together with >=3 acquired
resistance genes, in the lineage-stratified panel and re-weighted to national frequency.

This is the definition used for comparability with Wyres et al. 2020b, and it is the
source of the two convergence figures quoted in the Results and Discussion. The panel
rate is a raw proportion of the 452 typed genomes; the weighted estimate rescales each
lineage's panel rate by that lineage's frequency among MLST-typed Chinese records.

BV-BRC labels an ST in either of two forms, MLST.klebsiella.<N> or
MLST.Klebsiella_pneumoniae.<N>; 51_verify_mlst_labels.py established that the two denote
the same scheme, so both are counted here.

Run from the project root:  cd ~/CRKP && python3 scripts/63_national_convergence.py
Inputs : 30_lineage_panel/kleborate/*_output.txt, 09_public/lineage_panel_selected.tsv,
         09_public/bvbrc_china_all.tsv
Outputs: stdout only.
"""
import csv, pathlib, re
from collections import Counter

ROOT = pathlib.Path(__file__).resolve().parent.parent
LABEL = re.compile(r'MLST\.(?:Klebsiella_pneumoniae|klebsiella)\.(\S+)$')

rows = list(csv.DictReader(
    open(ROOT / '30_lineage_panel' / 'kleborate' / 'general__contig_stats_output.txt'),
    delimiter='\t'))
panel_st = {r['genome_id']: r['panel_ST'] for r in csv.DictReader(
    open(ROOT / '09_public' / 'lineage_panel_selected.tsv'), delimiter='\t')}
col = {c.rsplit('__', 1)[-1]: c for c in rows[0]}

per = {}
for r in rows:
    gid = re.sub(r'\.fna$', '', r['strain'])
    lineage = panel_st.get(gid)
    if not lineage:
        continue
    aerobactin = (r.get(col['Aerobactin'], '-') or '-').strip() not in ('-', '')
    try:
        nres = float(r.get(col['num_resistance_genes'], '0') or 0)
    except ValueError:
        nres = 0.0
    t = per.setdefault(lineage, [0, 0])
    t[0] += 1
    t[1] += aerobactin and nres >= 3

n = sum(t[0] for t in per.values())
k = sum(t[1] for t in per.values())
print(f'panel: {k}/{n} convergent ({100 * k / n:.1f}%)')

nat = Counter()
for r in csv.DictReader(open(ROOT / '09_public' / 'bvbrc_china_all.tsv'), delimiter='\t'):
    m = LABEL.search((r.get('mlst') or '').strip())
    if m and m.group(1) != '-':
        nat['ST' + m.group(1)] += 1
N = sum(nat.values())
w = sum(nat.get(L, 0) for L in per)
est = sum(nat.get(L, 0) * (t[1] / t[0]) for L, t in per.items()) / w
print(f'weighted national estimate: {100 * est:.1f}%')
print(f'  weights cover {100 * w / N:.1f}% of the {N} MLST-typed Chinese records')
