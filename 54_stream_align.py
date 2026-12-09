#!/usr/bin/env python3
"""Fetch, align and discard, one genome at a time.

Only the per-ST reference genomes stay on disk. Every other genome is fetched,
aligned against its own reference and against the reference of each partner ST,
reduced to a window profile of a few kilobytes, and deleted. Re-running skips
whatever is already cached, so the job can be stopped and resumed.
"""
import csv, importlib.util, json, os, subprocess, sys, time
from pathlib import Path
from collections import defaultdict

ROOT = Path(os.environ.get('ROOT', Path.home() / 'CRKP'))
G = ROOT / '50_global'
REFS = G / 'refs'; REFS.mkdir(parents=True, exist_ok=True)
TMP = G / '_tmp'; TMP.mkdir(parents=True, exist_ok=True)
CACHE = G / 'cache'; CACHE.mkdir(parents=True, exist_ok=True)
MM2 = os.environ.get('MINIMAP2', 'minimap2')

spec = importlib.util.spec_from_file_location('v5', ROOT / 'scripts' / '47_slv_scan_v5.py')
v5 = importlib.util.module_from_spec(spec); spec.loader.exec_module(v5)
v5.check_minimap2()
WIN = v5.WIN

man = list(csv.DictReader((G / 'manifest.tsv').open(), delimiter='\t'))
partners = {r['st']: [x for x in r['partners'].split(',') if x]
            for r in csv.DictReader((G / 'partners.tsv').open(), delimiter='\t')}
refs = {r['st']: r['genome_id'] for r in man if r['role'] == 'reference'}

def fetch(gid, dest):
    if dest.exists() and dest.stat().st_size:
        return True
    url = (f'https://www.bv-brc.org/api/genome_sequence/?eq(genome_id,{gid})'
           '&http_accept=application/dna+fasta&limit(10000)')
    for attempt in range(3):
        p = subprocess.run(['curl', '-fsSL', '--max-time', '240', url, '-o', str(dest)],
                           capture_output=True)
        if p.returncode == 0 and dest.exists() and dest.stat().st_size:
            with dest.open() as fh:
                if fh.readline().startswith('>'):
                    return True
        dest.unlink(missing_ok=True)
        time.sleep(2 * (attempt + 1))
    return False

print(f'references: {len(refs)}')
missing = [st for st, gid in refs.items() if not (REFS / f'ST{st}_{gid}.fna').exists()]
for i, st in enumerate(missing, 1):
    gid = refs[st]
    ok = fetch(gid, REFS / f'ST{st}_{gid}.fna')
    print(f'\r  reference {i}/{len(missing)} ST{st} {"ok" if ok else "FAILED"}   ', end='')
print()

refpath, refmeta = {}, {}
for st, gid in refs.items():
    p = REFS / f'ST{st}_{gid}.fna'
    if p.exists():
        refpath[st] = p
        off, length = v5.contig_offsets(p)
        refmeta[st] = (off, length // WIN + 1)
print(f'references on disk: {len(refpath)}')

jobs = defaultdict(list)          # genome -> list of reference STs to align against
for r in man:
    st, gid = r['st'], r['genome_id']
    targets = [st] + [p for p in partners.get(st, []) if p in refpath]
    if st not in refpath:
        continue
    for t in targets:
        if t in refpath:
            jobs[(st, gid)].append(t)

todo = []
for (st, gid), targets in jobs.items():
    need = [t for t in targets
            if not (CACHE / f'{refpath[t].stem}__ST{st}_{gid}.v5.json').exists()]
    if need:
        todo.append((st, gid, need))
print(f'genomes needing work: {len(todo)} of {len(jobs)}')

done = failed = 0
t0 = time.time()
for i, (st, gid, need) in enumerate(todo, 1):
    local = REFS / f'ST{st}_{gid}.fna'
    tmp = local if local.exists() else TMP / f'ST{st}_{gid}.fna'
    if not fetch(gid, tmp):
        failed += 1
        print(f'\n  fetch failed: ST{st} {gid}')
        continue
    for t in need:
        off, nwin = refmeta[t]
        v5.CACHE = CACHE
        v5.profile(refpath[t], tmp, nwin, off)
    if tmp.parent == TMP:
        tmp.unlink(missing_ok=True)
    done += 1
    if i % 10 == 0 or i == len(todo):
        el = time.time() - t0
        rate = el / i
        print(f'\r  {i}/{len(todo)}  done {done} failed {failed}  '
              f'{rate:.1f}s each, about {(len(todo)-i)*rate/3600:.1f} h left   ', end='')
print(f'\nfinished: {done} genomes aligned, {failed} failed')
print(f'cache entries: {len(list(CACHE.glob("*.json")))}')
