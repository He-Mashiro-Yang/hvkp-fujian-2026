#!/usr/bin/env python3
"""The same SLV scan, run entirely on this study's own 38 isolates.

ST23 is represented by 12 isolates, enough to define within-lineage variation,
so each single-locus variant of ST23 in the collection can be tested against
the same control set: ST218 (infB), ST1265 (phoE) and the novel ST23-1LV.
The decision rule is 47_slv_scan_v5.py's, unchanged. Both directions cannot be
run here, because each variant is a single isolate and has no controls of its
own, so the call is one-directional and is reported as such.
"""
import csv, importlib.util, json, os, re, statistics as stat
from pathlib import Path

ROOT = Path(os.environ.get('ROOT', Path.home() / 'CRKP'))
GEN = ROOT / 'genomes'
OUT = ROOT / '58_inhouse_slv'; OUT.mkdir(exist_ok=True)

spec = importlib.util.spec_from_file_location('v5', ROOT / 'scripts' / '47_slv_scan_v5.py')
v5 = importlib.util.module_from_spec(spec); spec.loader.exec_module(v5)
v5.check_minimap2()
v5.CACHE = OUT / 'cache'; v5.CACHE.mkdir(exist_ok=True)
v5.OUT = OUT
WIN, LOCI = v5.WIN, v5.LOCI

TABLE_S1 = Path(os.environ.get('TABLE_S1', ROOT / 'TableS1.tsv'))
s1 = list(csv.DictReader(TABLE_S1.open(), delimiter='\t'))
st_of = {r['Isolate']: r['ST'] for r in s1}
n50 = {r['Isolate']: float(r['N50 (kb)']) for r in s1}

st23 = sorted([i for i, s in st_of.items() if s == 'ST23'], key=lambda i: -n50[i])
REF, CTRL = st23[0], st23[1:]
TESTS = [(i, st_of[i]) for i in st_of if st_of[i] in ('ST218', 'ST1265', 'ST23-1LV')]
# the MLST locus that differs from ST23 in each case
# the MLST locus that differs from ST23, read off the Kleborate allele calls
DIFF = {'ST218': 'infB', 'ST1265': 'phoE', 'ST23-1LV': 'tonB'}

print(f'reference  {REF} (ST23, N50 {n50[REF]:.0f} kb)')
print(f'controls   {len(CTRL)} other ST23 isolates: {", ".join(CTRL)}')
print(f'tests      {", ".join(f"{i} ({s})" for i, s in sorted(TESTS))}')

ref = GEN / f'{REF}.fasta'
off, reflen = v5.contig_offsets(ref)
nwin = reflen // WIN + 1
print(f'reference length {reflen/1e6:.2f} Mb in {len(off)} contigs, {nwin} windows\n')

# allele profile of ST23, to place the seven loci on the reference
prof = {r['ST']: {L: r[L] for L in LOCI}
        for r in csv.DictReader((ROOT / '12_st1265/profiles.tsv').open(), delimiter='\t')
        if all(r.get(L) for L in LOCI)}
lpos = {L: v5.locus_window(ref, L, prof['23'][L], nwin, off) for L in LOCI}
print('MLST loci on the reference:')
for L in LOCI:
    print(f'  {L:6s} {"not located" if lpos[L] is None else f"{lpos[L]*WIN/1e6:.2f} Mb"}')

# virulence loci on the reference, from the VFDB hits already called for it.
# The chromosomal ones (colibactin, capsule, allantoin, yersiniabactin) can fall
# inside a replacement; the plasmid-borne ones (iuc, iro, rmp) cannot, and serve
# as a negative control on the coordinate conversion.
GROUPS = {'colibactin (clb)': r'^clb',
          'capsule (cps)': r'^(galF|ugd|wcaJ|gmd|wzi|wza|wzb|wzc|rml)',
          'allantoin (all)': r'^all',
          'yersiniabactin (ybt)': r'^(ybt|irp|fyuA)',
          'aerobactin (iuc, plasmid)': r'^(iuc|iut)',
          'salmochelin (iro, plasmid)': r'^iro',
          'rmpA/rmpA2 (plasmid)': r'^rmp'}
marker = {}
vf = ROOT / '02_typing/vfdb.tsv'
if vf.exists():
    hits = {}
    for r in csv.DictReader(vf.open(), delimiter='\t'):
        if not r['#FILE'].endswith(f'/{REF}.fasta'):
            continue
        base = off.get(r['SEQUENCE'])
        if base is None:
            continue
        mid = base + (int(r['START']) + int(r['END'])) // 2
        for name, pat in GROUPS.items():
            if re.match(pat, r['GENE']):
                hits.setdefault(name, []).append(mid)
    marker = {k: sorted(v) for k, v in hits.items()}

ctrl = []
for q in CTRL:
    s, a = v5.profile(ref, GEN / f'{q}.fasta', nwin, off)
    if s: ctrl.append((s, a))
print(f'\ncontrol profiles: {len(ctrl)}')
ok = lambda a, w: a[w] >= WIN * 0.5

def ctrl_upper(w):
    v = [s[w] / a[w] for s, a in ctrl if ok(a, w)]
    return max(v) if v else None
cu = [ctrl_upper(w) for w in range(nwin)]
breaks = {v // WIN for v in off.values()}

rows = []
for iso, st in sorted(TESTS):
    s, a = v5.profile(ref, GEN / f'{iso}.fasta', nwin, off)
    if not s:
        print(f'{iso}: alignment failed'); continue
    dt = [s[w] / a[w] if ok(a, w) else None for w in range(nwin)]
    hot = [w for w in range(nwin)
           if dt[w] is not None and cu[w] is not None
           and dt[w] >= v5.FLOOR and dt[w] > cu[w]]
    tracts, cur = [], []
    for w in hot:
        crosses = cur and any(b in range(cur[-1] + 1, w + 1) for b in breaks)
        if cur and w - cur[-1] <= v5.GAP + 1 and not crosses:
            cur.append(w)
        else:
            if cur: tracts.append(cur)
            cur = [w]
    if cur: tracts.append(cur)
    tracts = [t for t in tracts if (t[-1] - t[0] + 1) * WIN >= v5.MIN_TRACT]
    inside = lambda w: next((t for t in tracts if w is not None and t[0] <= w <= t[-1]), None)
    locus = DIFF[st]
    hit = inside(lpos.get(locus)) if locus in lpos else None
    shared = [L for L in LOCI if L != locus and lpos[L] is not None]
    nin = sum(1 for L in shared if inside(lpos[L]))
    cov = sum(t[-1] - t[0] + 1 for t in tracts) * WIN / reflen
    big = sorted(((t[-1] - t[0] + 1) * WIN, t[0] * WIN, (t[-1] + 1) * WIN) for t in tracts)[::-1]
    print(f'\n--- {iso}  {st}  (differs at {locus}) ---')
    print(f'  tracts {len(tracts)}, covering {100*cov:.1f}% of the reference')
    print(f'  largest: ' + '; '.join(f'{L/1000:.0f} kb at {s0/1e6:.2f}-{e/1e6:.2f} Mb' for L, s0, e in big[:4]))
    print(f'  differing locus {locus} in a tract: ' +
          (f'YES, {(hit[-1]-hit[0]+1)*WIN/1000:.0f} kb at {hit[0]*WIN/1e6:.2f}-{(hit[-1]+1)*WIN/1e6:.2f} Mb'
           if hit else 'no'))
    print(f'  shared loci in a tract: {nin}/{len(shared)}')
    if marker:
        print('  virulence loci of the reference inside a tract:')
        for name, mids in marker.items():
            ins = sum(1 for m in mids if inside(m // WIN))
            span = f'{mids[0]/1e6:.2f}-{mids[-1]/1e6:.2f} Mb'
            print(f'    {name:28s} {ins:2d}/{len(mids):2d} genes   ({span})')
    rows.append(dict(isolate=iso, st=st, locus=locus, n_tracts=len(tracts),
                     tract_coverage=round(cov, 4),
                     tract_bp_at_locus=((hit[-1]-hit[0]+1)*WIN if hit else 0),
                     tract_start=(hit[0]*WIN if hit else ''),
                     tract_end=((hit[-1]+1)*WIN if hit else ''),
                     largest_tracts='; '.join(f'{L}@{s0}-{e}' for L, s0, e in big[:5]),
                     n_shared_located=len(shared), n_shared_in_tract=nin,
                     call='yes' if hit else 'no'))

with (OUT / 'inhouse_slv.tsv').open('w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
    w.writeheader(); w.writerows(rows)
(OUT / 'locus_pos.json').write_text(json.dumps({k: v for k, v in lpos.items()}))
print(f'\nwritten: {OUT / "inhouse_slv.tsv"}')
