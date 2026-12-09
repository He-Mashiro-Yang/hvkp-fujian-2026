#!/usr/bin/env python3
"""Check whether BV-BRC's two MLST labels use the same numbering.

BV-BRC records carry either MLST.klebsiella.<N> or MLST.Klebsiella_pneumoniae.<N>.
If the two are the same scheme the survey can use all 38,000 records; if not it
can use only the 5,700 that carry the second label. The test types a sample of
genomes from scratch, against the allele sequences and profile table already in
the project, and compares the result with the label.
"""
import csv, os, random, re, subprocess, sys
from pathlib import Path
from collections import defaultdict

ROOT = Path(os.environ.get('ROOT', Path.home() / 'CRKP'))
MM2 = os.environ.get('MINIMAP2', 'minimap2')
LOCI = ['gapA', 'infB', 'mdh', 'pgi', 'phoE', 'rpoB', 'tonB']
N_EACH = int(os.environ.get('N_EACH', 8))
TMP = ROOT / '50_global' / '_verify'; TMP.mkdir(parents=True, exist_ok=True)

prof = {}
for r in csv.DictReader((ROOT / '12_st1265/profiles.tsv').open(), delimiter='\t'):
    if all(r.get(L) for L in LOCI):
        prof[tuple(r[L] for L in LOCI)] = r['ST']
print(f'profiles loaded: {len(prof)}')

rows = list(csv.DictReader((ROOT / '50_global/bvbrc_kp_all.tsv').open(encoding='utf-8',
                                                                    errors='replace'),
                           delimiter='\t'))
groups = defaultdict(list)
for r in rows:
    m = re.search(r'MLST\.(klebsiella|Klebsiella_pneumoniae)\.(\d+)', r.get('mlst') or '')
    if not m:
        continue
    try:
        if int(r.get('contigs') or 10**9) > 300: continue
        if int(r.get('contig_n50') or 0) < 30000: continue
    except ValueError:
        continue
    groups[m.group(1)].append((m.group(2), r['genome_id']))
for k, v in groups.items():
    print(f'  label {k}: {len(v)} quality genomes')

def fetch(gid):
    f = TMP / f'{gid}.fna'
    if f.exists() and f.stat().st_size:
        return f
    url = (f'https://www.bv-brc.org/api/genome_sequence/?eq(genome_id,{gid})'
           '&http_accept=application/dna+fasta&limit(10000)')
    p = subprocess.run(['curl', '-fsSL', '--max-time', '180', url, '-o', str(f)],
                       capture_output=True)
    if p.returncode != 0 or not f.exists() or not f.stat().st_size:
        f.unlink(missing_ok=True); return None
    return f

def type_genome(fna):
    """Return the ST by exact full-length allele matches, or None."""
    alleles = {}
    for L in LOCI:
        fa = ROOT / '12_st1265' / f'{L}.fasta'
        qlen = {}
        name = None
        for line in fa.open():
            if line.startswith('>'):
                name = line[1:].strip(); qlen[name] = 0
            else:
                qlen[name] += len(line.strip())
        p = subprocess.run([MM2, '-cx', 'asm20', '-N', '50', str(fna), str(fa)],
                           capture_output=True)
        best = None
        for line in p.stdout.split(b'\n'):
            f = line.split(b'\t')
            if len(f) < 11:
                continue
            try:
                q = f[0].decode(); nm = int(f[9]); bl = int(f[10])
            except (ValueError, UnicodeDecodeError):
                continue
            if nm == qlen.get(q) and bl == qlen.get(q):     # exact, full length
                best = q.rsplit('_', 1)[-1]; break
        if best is None:
            return None
        alleles[L] = best
    return prof.get(tuple(alleles[L] for L in LOCI))

random.seed(20261208)
print()
for label, items in groups.items():
    sample = random.sample(items, min(N_EACH, len(items)))
    agree = disagree = failed = 0
    print(f'=== {label} ===')
    for st_label, gid in sample:
        f = fetch(gid)
        if f is None:
            print(f'  {gid}: download failed'); failed += 1; continue
        st_called = type_genome(f)
        f.unlink(missing_ok=True)
        if st_called is None:
            print(f'  {gid}: label ST{st_label} -> could not type'); failed += 1
        elif st_called == st_label:
            print(f'  {gid}: label ST{st_label} -> ST{st_called}  agree'); agree += 1
        else:
            print(f'  {gid}: label ST{st_label} -> ST{st_called}  DISAGREE'); disagree += 1
    print(f'  agree {agree}, disagree {disagree}, not typed {failed}\n')
print('If both labels agree with the independent typing, the two are the same '
      'scheme and the survey can use every record.')
