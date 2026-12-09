#!/usr/bin/env python3
"""Same work as 54_stream_align.py, with several downloads in flight.

The serial version spends most of each genome's time waiting on the BV-BRC
download, so a few workers cut the wall-clock time by roughly that factor.
Each worker fetches into its own temporary file, aligns against the references
that genome is needed for, writes the window profiles, and deletes the genome.
Cache entries are per reference-query pair, so workers never write the same
file, and anything already cached is skipped: this can be started over the
serial run's output without repeating work.
"""
import csv, importlib.util, os, queue, subprocess, sys, threading, time
from pathlib import Path
from collections import defaultdict

ROOT = Path(os.environ.get('ROOT', Path.home() / 'CRKP'))
G = ROOT / '50_global'
REFS = G / 'refs'
TMP = G / '_tmp'; TMP.mkdir(parents=True, exist_ok=True)
CACHE = G / 'cache'; CACHE.mkdir(parents=True, exist_ok=True)
WORKERS = int(os.environ.get('WORKERS', 3))
STAGGER = float(os.environ.get('STAGGER', 0.4))   # seconds between download starts

spec = importlib.util.spec_from_file_location('v5', ROOT / 'scripts' / '47_slv_scan_v5.py')
v5 = importlib.util.module_from_spec(spec); spec.loader.exec_module(v5)
v5.check_minimap2()
v5.CACHE = CACHE
WIN = v5.WIN

man = list(csv.DictReader((G / 'manifest.tsv').open(), delimiter='\t'))
partners = {r['st']: [x for x in r['partners'].split(',') if x]
            for r in csv.DictReader((G / 'partners.tsv').open(), delimiter='\t')}
refs = {r['st']: r['genome_id'] for r in man if r['role'] == 'reference'}

refpath, refmeta = {}, {}
for st, gid in refs.items():
    p = REFS / f'ST{st}_{gid}.fna'
    if p.exists() and p.stat().st_size:
        refpath[st] = p
        off, length = v5.contig_offsets(p)
        refmeta[st] = (off, length // WIN + 1)
print(f'references on disk: {len(refpath)} of {len(refs)}')
if len(refpath) < len(refs):
    print('  missing references are skipped; rerun 54_stream_align.py to fetch them')

todo = []
for r in man:
    st, gid = r['st'], r['genome_id']
    if st not in refpath:
        continue
    targets = [st] + [p for p in partners.get(st, []) if p in refpath]
    need = [t for t in targets
            if not (CACHE / f'{refpath[t].stem}__ST{st}_{gid}.v5.json').exists()]
    if need:
        todo.append((st, gid, need))
total_profiles = sum(len(n) for _, _, n in todo)
print(f'genomes to do: {len(todo)}   profiles to write: {total_profiles}')
if not todo:
    sys.exit(0)

q = queue.Queue()
for item in todo:
    q.put(item)

lock = threading.Lock()
state = {'done': 0, 'failed': 0, 'profiles': 0, 'start': time.time()}
gate = threading.Semaphore(1)

def fetch(gid, dest):
    url = (f'https://www.bv-brc.org/api/genome_sequence/?eq(genome_id,{gid})'
           '&http_accept=application/dna+fasta&limit(10000)')
    for attempt in range(3):
        with gate:                      # stagger the starts, not the transfers
            time.sleep(STAGGER)
        p = subprocess.run(['curl', '-fsSL', '--max-time', '300', url, '-o', str(dest)],
                           capture_output=True)
        if p.returncode == 0 and dest.exists() and dest.stat().st_size:
            with dest.open() as fh:
                if fh.readline().startswith('>'):
                    return True
        dest.unlink(missing_ok=True)
        time.sleep(3 * (attempt + 1))
    return False

def worker(wid):
    while True:
        try:
            st, gid, need = q.get_nowait()
        except queue.Empty:
            return
        tmp = TMP / f'w{wid}_ST{st}_{gid}.fna'
        try:
            if not fetch(gid, tmp):
                with lock:
                    state['failed'] += 1
                continue
            n = 0
            for t in need:
                off, nwin = refmeta[t]
                s, _ = v5.profile(refpath[t], tmp, nwin, off)
                n += 1 if s else 0
            with lock:
                state['done'] += 1; state['profiles'] += n
        finally:
            tmp.unlink(missing_ok=True)
            q.task_done()

threads = [threading.Thread(target=worker, args=(i,), daemon=True) for i in range(WORKERS)]
for t in threads:
    t.start()

while any(t.is_alive() for t in threads):
    time.sleep(20)
    with lock:
        d, f, pr = state['done'], state['failed'], state['profiles']
    el = time.time() - state['start']
    if d:
        rate = el / d
        left = (len(todo) - d - f) * rate / WORKERS * WORKERS
        print(f'\r  genomes {d}/{len(todo)}  failed {f}  profiles {pr}  '
              f'{rate:.1f}s each, about {left/3600:.1f} h left   ', end='', flush=True)
for t in threads:
    t.join()
print(f"\nfinished: {state['done']} genomes, {state['failed']} failed, "
      f"{state['profiles']} profiles written")
print(f'cache entries: {len(list(CACHE.glob("*.json")))}')
