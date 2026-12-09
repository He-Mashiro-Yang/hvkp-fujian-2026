#!/usr/bin/env python3
"""Aggregate the global SLV survey from the cached window profiles.

Reads 50_global/{manifest,partners,pairs}.tsv and the profiles written by
54_stream_align.py / 55_stream_parallel.py, and applies exactly the decision
rule of 47_slv_scan_v5.py: a window counts as excess only if the test ST's
median density there exceeds the highest density any control genome of the
reference ST reaches in that same window; tracts are merged across short gaps
but never across a contig boundary; and the differing locus is judged against
the six shared loci inside the same pair.

The profiles are read only. The two aligners named the same profile two ways
(the parallel one prefixed the query with its worker id), so keys are
normalised here.
"""
import csv, importlib.util, json, os, re, statistics as st, subprocess, sys
from pathlib import Path
from collections import defaultdict

ROOT = Path(os.environ.get('ROOT', Path.home() / 'CRKP'))
G = ROOT / '50_global'
REFS, CACHE = G / 'refs', G / 'cache'
LOCUS_CACHE = G / 'locus_pos.json'

spec = importlib.util.spec_from_file_location('v5', ROOT / 'scripts' / '47_slv_scan_v5.py')
v5 = importlib.util.module_from_spec(spec); spec.loader.exec_module(v5)
WIN, LOCI, MIN_CONTROL = v5.WIN, v5.LOCI, v5.MIN_CONTROL
FLOOR, GAP, MIN_TRACT = v5.FLOOR, v5.GAP, v5.MIN_TRACT

# ---- index the cached profiles, normalising the two naming schemes ----
prof_file = {}
for f in CACHE.glob('*.v5.json'):
    ref, _, qry = f.stem[:-3].partition('__')
    qry = re.sub(r'^w\d+_', '', qry)
    prof_file[(ref, qry)] = f

def load(ref_stem, qry_stem, nwin):
    f = prof_file.get((ref_stem, qry_stem))
    if not f:
        return None, None
    try:
        d = json.loads(f.read_text())
    except Exception:
        return None, None
    if d.get('nwin') != nwin:
        return None, None
    return d['snps'], d['alen']

# ---- inputs ----
man = list(csv.DictReader((G / 'manifest.tsv').open(), delimiter='\t'))
pairs = list(csv.DictReader((G / 'pairs.tsv').open(), delimiter='\t'))
alleles = {r['ST']: {L: r[L] for L in LOCI}
           for r in csv.DictReader((ROOT / '12_st1265/profiles.tsv').open(), delimiter='\t')
           if all(r.get(L) for L in LOCI)}

refs, members = {}, defaultdict(list)
for r in man:
    stem = f"ST{r['st']}_{r['genome_id']}"
    if r['role'] == 'reference':
        refs[r['st']] = stem
    else:
        members[r['st']].append(stem)

refpath, refmeta = {}, {}
for s, stem in refs.items():
    p = REFS / f'{stem}.fna'
    if p.exists():
        off, length = v5.contig_offsets(p)
        refpath[s] = p
        refmeta[s] = (off, length, length // WIN + 1)

# ---- locus positions in each reference, cached on disk ----
lpos = json.loads(LOCUS_CACHE.read_text()) if LOCUS_CACHE.exists() else {}
need = [s for s in refpath if s not in lpos]
if need:
    v5.check_minimap2()
    v5.OUT = G
    for i, s in enumerate(need, 1):
        off, _, nwin = refmeta[s]
        prof = alleles.get(s, {})
        lpos[s] = {L: v5.locus_window(refpath[s], L, prof.get(L, ''), nwin, off)
                   for L in LOCI}
        print(f'\r  locating MLST loci {i}/{len(need)}   ', end='')
        if i % 20 == 0 or i == len(need):
            LOCUS_CACHE.write_text(json.dumps(lpos))
    print()
    LOCUS_CACHE.write_text(json.dumps(lpos))

# ---- one direction, same rule as v5 ----
def one_direction(a, b, locus):
    """Reference ST a, test ST b."""
    if a not in refpath or b not in refs:
        return None
    off, reflen, nwin = refmeta[a]
    ctrl, test = [], []
    for q in members.get(a, []):
        s, al = load(refs[a], q, nwin)
        if s: ctrl.append((s, al))
    for q in [refs[b]] + members.get(b, []):
        s, al = load(refs[a], q, nwin)
        if s: test.append((s, al))
    if len(ctrl) < MIN_CONTROL or not test:
        return None
    ok = lambda al, w: al[w] >= WIN * 0.5
    def med(group, w):
        v = [s[w] / al[w] for s, al in group if ok(al, w)]
        return st.median(v) if v else None
    def ctrl_upper(w):
        v = [s[w] / al[w] for s, al in ctrl if ok(al, w)]
        return max(v) if v else None
    dt = [med(test, w) for w in range(nwin)]
    cu = [ctrl_upper(w) for w in range(nwin)]
    hot = [w for w in range(nwin)
           if dt[w] is not None and cu[w] is not None
           and dt[w] >= FLOOR and dt[w] > cu[w]]
    breaks = {v // WIN for v in off.values()}
    tracts, cur = [], []
    for w in hot:
        crosses = cur and any(x in range(cur[-1] + 1, w + 1) for x in breaks)
        if cur and w - cur[-1] <= GAP + 1 and not crosses:
            cur.append(w)
        else:
            if cur: tracts.append(cur)
            cur = [w]
    if cur: tracts.append(cur)
    tracts = [t for t in tracts if (t[-1] - t[0] + 1) * WIN >= MIN_TRACT]
    inside = lambda w: next((t for t in tracts
                             if w is not None and t[0] <= w <= t[-1]), None)
    pos = lpos.get(a, {})
    lw = pos.get(locus)
    hit = inside(lw)
    shared = [L for L in LOCI if L != locus]
    found = [L for L in shared if pos.get(L) is not None]
    return dict(ref=refs[a], ref_bp=reflen, n_contigs=len(off),
                n_control=len(ctrl), n_test=len(test),
                locus_window='' if lw is None else lw * WIN,
                n_tracts=len(tracts),
                total_tract_bp=sum(t[-1] - t[0] + 1 for t in tracts) * WIN,
                tract_coverage=round(sum(t[-1] - t[0] + 1 for t in tracts) * WIN / reflen, 4),
                tract_bp_at_locus=((hit[-1] - hit[0] + 1) * WIN if hit else 0),
                n_shared_located=len(found),
                n_shared_in_tract=sum(1 for L in found if inside(pos[L])),
                call='yes' if hit else ('no' if lw is not None else 'locus_not_found'))

# ---- clonal complexes among the surveyed STs ----
adj = defaultdict(set)
for pr in pairs:
    adj[pr['st_a']].add(pr['st_b']); adj[pr['st_b']].add(pr['st_a'])
comp, seen = {}, set()
for s0 in adj:
    if s0 in seen: continue
    stack, mem = [s0], []
    while stack:
        x = stack.pop()
        if x in seen: continue
        seen.add(x); mem.append(x); stack.extend(adj[x] - seen)
    name = 'CC' + min(mem, key=int)
    for m in mem: comp[m] = name

rows = []
for k, pr in enumerate(pairs, 1):
    a, b, loc = pr['st_a'], pr['st_b'], pr['locus']
    fwd, rev = one_direction(a, b, loc), one_direction(b, a, loc)
    calls = [d['call'] for d in (fwd, rev) if d]
    if len(calls) < 2:
        verdict = 'untestable'
    elif calls[0] == calls[1] == 'yes':
        verdict = 'yes'
    elif calls[0] == calls[1] == 'no':
        verdict = 'no'
    else:
        verdict = 'discordant'
    row = dict(st_a=a, st_b=b, locus=loc, complex=comp.get(a, ''), verdict=verdict,
               n_a=pr.get('n_a', ''), n_b=pr.get('n_b', ''))
    for tag, d in (('fwd', fwd), ('rev', rev)):
        for f in ('call', 'tract_bp_at_locus', 'total_tract_bp', 'tract_coverage',
                  'n_tracts', 'n_shared_located', 'n_shared_in_tract',
                  'n_contigs', 'n_control', 'n_test', 'locus_window', 'ref'):
            row[f'{tag}_{f}'] = (d[f] if d else '')
    rows.append(row)
    if k % 20 == 0 or k == len(pairs):
        print(f'\r  pairs {k}/{len(pairs)}   ', end='')
print()

out = G / 'global_scan_v5.tsv'
with out.open('w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
    w.writeheader(); w.writerows(rows)
print(f'written: {out}')

for v in ('yes', 'no', 'discordant', 'untestable'):
    print(f'  {v:11s} {sum(1 for r in rows if r["verdict"] == v):3d}')
