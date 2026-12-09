#!/usr/bin/env python3
"""Select the SLV pairs for the full survey and the genomes needed to test them.

Reads the global BV-BRC metadata, accepting both MLST label forms, which a
sample check found to use the same numbering. References are chosen for
contiguity, because the pilot showed draft references truncate tracts at contig
boundaries and understate their length.
"""
import csv, collections, itertools, os, re
from pathlib import Path

ROOT = Path(os.environ.get('ROOT', Path.home() / 'CRKP'))
OUT = ROOT / '50_global'; OUT.mkdir(exist_ok=True)
LOCI = ['gapA', 'infB', 'mdh', 'pgi', 'phoE', 'rpoB', 'tonB']
MIN_PER_ST = int(os.environ.get('MIN_PER_ST', 8))
TAKE_PER_ST = int(os.environ.get('TAKE_PER_ST', 8))
MAX_CONTIGS, MIN_N50 = 500, 20000

prof = {r['ST']: tuple(r[L] for L in LOCI)
        for r in csv.DictReader((ROOT / '12_st1265/profiles.tsv').open(), delimiter='\t')
        if all(r.get(L) for L in LOCI)}

pairs = set()
for drop in range(7):
    b = collections.defaultdict(list)
    for st, p in prof.items():
        b[tuple(p[i] for i in range(7) if i != drop)].append(st)
    for v in b.values():
        if len(v) > 1:
            for x, y in itertools.combinations(sorted(v, key=int), 2):
                if sum(prof[x][i] != prof[y][i] for i in range(7)) == 1:
                    pairs.add((x, y))

by_st = collections.defaultdict(list)
for r in csv.DictReader((OUT / 'bvbrc_kp_all.tsv').open(encoding='utf-8', errors='replace'),
                        delimiter='\t'):
    m = re.search(r'MLST\.(?:klebsiella|Klebsiella_pneumoniae)\.(\d+)', r.get('mlst') or '')
    if not m:
        continue
    try:
        c = int(r.get('contigs') or 10**9); n50 = int(r.get('contig_n50') or 0)
    except ValueError:
        continue
    if c > MAX_CONTIGS or n50 < MIN_N50:
        continue
    r['_contigs'] = c
    by_st[m.group(1)].append(r)
for st in by_st:
    by_st[st].sort(key=lambda r: r['_contigs'])     # most contiguous first

sel = sorted([(a, b) for a, b in pairs
              if len(by_st.get(a, [])) >= MIN_PER_ST and len(by_st.get(b, [])) >= MIN_PER_ST],
             key=lambda x: (int(x[0]), int(x[1])))
sts = sorted({s for p in sel for s in p}, key=int)
print(f'SLV pairs in the scheme: {len(pairs)}')
print(f'pairs with >= {MIN_PER_ST} quality genomes each side: {len(sel)}  ({len(sts)} STs)')

def dl(a, b):
    i = [i for i in range(7) if prof[a][i] != prof[b][i]][0]
    return LOCI[i], prof[a][i], prof[b][i]

with (OUT / 'pairs.tsv').open('w', newline='') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(['st_a', 'st_b', 'locus', 'allele_a', 'allele_b', 'n_a', 'n_b'])
    for a, b in sel:
        w.writerow([a, b, *dl(a, b), len(by_st[a]), len(by_st[b])])

with (OUT / 'manifest.tsv').open('w', newline='') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(['st', 'role', 'genome_id', 'contigs', 'n50', 'country', 'year'])
    nref = nmem = 0
    for st in sts:
        for i, r in enumerate(by_st[st][:TAKE_PER_ST]):
            w.writerow([st, 'reference' if i == 0 else 'member', r['genome_id'],
                        r['_contigs'], r.get('contig_n50'),
                        r.get('isolation_country'), r.get('collection_year')])
            nref += (i == 0); nmem += (i > 0)
    print(f'genomes: {nref} references (kept) + {nmem} members (streamed) = {nref + nmem}')

partners = collections.defaultdict(set)
for a, b in sel:
    partners[a].add(b); partners[b].add(a)
with (OUT / 'partners.tsv').open('w', newline='') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(['st', 'partners'])
    for st in sts:
        w.writerow([st, ','.join(sorted(partners[st], key=int))])
align = sum(1 + len(partners[s]) for s in sts for _ in by_st[s][:TAKE_PER_ST])
print(f'alignments to run: about {align}')
refc = [by_st[s][0]['_contigs'] for s in sts]
print(f'reference contig counts: median {sorted(refc)[len(refc)//2]}, '
      f'{sum(1 for c in refc if c <= 5)} of {len(refc)} are near-complete')
print(f'written: {OUT}/pairs.tsv, manifest.tsv, partners.tsv')
