#!/usr/bin/env python3
"""Negative control for the SLV replacement scan.

The scan finds that the differing MLST locus of an SLV pair sits in a tract of
excess divergence with a median length of 240 kb. Part of that is guaranteed:
the locus differs by definition, so its window must be divergent. The question
the control answers is whether the surrounding tract means anything.

It runs the same machinery on pairs of STs from the same genome set that are
NOT single-locus variants, that is pairs differing at two, three or more loci.

What would support the replacement reading: SLV pairs are near-identical
genomes in which a long divergent block can only have been acquired, so they
should show low genome-wide tract coverage with a long tract at the differing
locus. As the number of differing loci rises the genomes diverge everywhere,
coverage should rise, and the contrast between differing and shared loci should
fade.

What would undermine it: pairs at every distance look alike, in which case the
tract around a differing locus is a property of ST-to-ST comparison in general
and says nothing about a replacement.
"""
import csv, importlib.util, itertools, os, sys
import statistics as st
from pathlib import Path
from collections import defaultdict

ROOT = Path(os.environ.get('ROOT', Path.home() / 'CRKP'))
OUT = ROOT / '40_slv'
GEN = OUT / 'genomes'
LOCI = ['gapA', 'infB', 'mdh', 'pgi', 'phoE', 'rpoB', 'tonB']
MAX_PAIRS = int(os.environ.get('MAX_PAIRS', 12))   # per difference class

spec = importlib.util.spec_from_file_location('v5', ROOT / 'scripts' / '47_slv_scan_v5.py')
v5 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v5)
v5.check_minimap2()

prof = {r['ST']: {L: r[L] for L in LOCI}
        for r in csv.DictReader((ROOT / '12_st1265/profiles.tsv').open(), delimiter='\t')
        if all(r.get(L) for L in LOCI)}

by_st = defaultdict(list)
for f in sorted(GEN.glob('*.fna')):
    by_st[f.name.split('_')[0][2:]].append(f)
sts = sorted((s for s in by_st if s in prof and len(by_st[s]) >= 4), key=int)
print(f'STs with >=4 genomes on disk: {len(sts)}')

def ndiff(a, b):
    return sum(prof[a][L] != prof[b][L] for L in LOCI)

buckets = defaultdict(list)
for a, b in itertools.combinations(sts, 2):
    k = ndiff(a, b)
    if 1 <= k <= 7:
        buckets[k].append((a, b))
for k in sorted(buckets):
    print(f'  {k} differing loci: {len(buckets[k])} pairs available')

def scan(a, b):
    """One direction, a as reference. Returns per-locus tract membership."""
    ref_g, test_g = by_st[a], by_st[b]
    if len(ref_g) < v5.MIN_CONTROL + 1 or not test_g:
        return None
    ref = ref_g[0]
    off, reflen = v5.contig_offsets(ref)
    nwin = reflen // v5.WIN + 1
    ctrl, test = [], []
    for q in ref_g[1:]:
        s, al = v5.profile(ref, q, nwin, off)
        if s: ctrl.append((s, al))
    for q in test_g:
        s, al = v5.profile(ref, q, nwin, off)
        if s: test.append((s, al))
    if len(ctrl) < v5.MIN_CONTROL or not test:
        return None
    ok = lambda al, w: al[w] >= v5.WIN * 0.5
    med = lambda g, w: (st.median([s[w] / al[w] for s, al in g if ok(al, w)])
                        if any(ok(al, w) for _, al in g) else None)
    cu = []
    for w in range(nwin):
        v = [s[w] / al[w] for s, al in ctrl if ok(al, w)]
        cu.append(max(v) if v else None)
    dt = [med(test, w) for w in range(nwin)]
    hot = [w for w in range(nwin)
           if dt[w] is not None and cu[w] is not None
           and dt[w] >= v5.FLOOR and dt[w] > cu[w]]
    breaks = {v // v5.WIN for v in off.values()}
    tracts, cur = [], []
    for w in hot:
        crosses = cur and any(x in range(cur[-1] + 1, w + 1) for x in breaks)
        if cur and w - cur[-1] <= v5.GAP + 1 and not crosses:
            cur.append(w)
        else:
            if cur: tracts.append(cur)
            cur = [w]
    if cur: tracts.append(cur)
    tracts = [t for t in tracts if (t[-1] - t[0] + 1) * v5.WIN >= v5.MIN_TRACT]
    cov = sum((t[-1] - t[0] + 1) for t in tracts) * v5.WIN / reflen
    res = {'cov': cov, 'n_contigs': len(off), 'diff': [], 'shared': []}
    for L in LOCI:
        w = v5.locus_window(ref, L, prof[a][L], nwin, off)
        if w is None:
            continue
        hit = next((t for t in tracts if t[0] <= w <= t[-1]), None)
        bp = (hit[-1] - hit[0] + 1) * v5.WIN if hit else 0
        (res['diff'] if prof[a][L] != prof[b][L] else res['shared']).append(bp)
    return res

rows = []
for k in sorted(buckets):
    import random
    random.seed(20261208)
    sel = buckets[k] if len(buckets[k]) <= MAX_PAIRS else random.sample(buckets[k], MAX_PAIRS)
    for a, b in sel:
        for x, y in ((a, b), (b, a)):
            r = scan(x, y)
            if not r or not r['diff']:
                continue
            rows.append(dict(ref_st=x, test_st=y, n_diff_loci=k, n_contigs=r['n_contigs'],
                             coverage=round(r['cov'], 4),
                             diff_in_tract=sum(1 for v in r['diff'] if v),
                             diff_total=len(r['diff']),
                             diff_median_bp=int(st.median(r['diff'])),
                             shared_in_tract=sum(1 for v in r['shared'] if v),
                             shared_total=len(r['shared'])))
            print(f"  ST{x} vs ST{y}  k={k}  cov={100*r['cov']:3.0f}%  "
                  f"diff {rows[-1]['diff_in_tract']}/{rows[-1]['diff_total']} "
                  f"(median {rows[-1]['diff_median_bp']:,} bp)  "
                  f"shared {rows[-1]['shared_in_tract']}/{rows[-1]['shared_total']}")

if rows:
    with (OUT / 'negative_control.tsv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
        w.writeheader(); w.writerows(rows)
    print('\n--- by number of differing loci ---')
    print(f"{'k':>3} {'dirs':>5} {'coverage':>9} {'diff in tract':>14} {'shared in tract':>16} {'diff tract bp':>14}")
    for k in sorted({r['n_diff_loci'] for r in rows}):
        sub = [r for r in rows if r['n_diff_loci'] == k]
        di = sum(r['diff_in_tract'] for r in sub); dt_ = sum(r['diff_total'] for r in sub)
        si = sum(r['shared_in_tract'] for r in sub); stot = sum(r['shared_total'] for r in sub)
        cov = st.median([r['coverage'] for r in sub])
        bp = st.median([r['diff_median_bp'] for r in sub if r['diff_median_bp']] or [0])
        print(f'{k:>3} {len(sub):>5} {100*cov:>8.0f}% {di}/{dt_:<3} = {100*di/dt_:>4.0f}%   '
              f'{si}/{stot:<4} = {100*si/stot:>4.0f}%   {bp:>12,.0f}')
    print(f'\nwritten: {OUT / "negative_control.tsv"}')
