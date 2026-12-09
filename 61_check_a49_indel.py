#!/usr/bin/env python3
"""Is A49's 10-bp mdh deletion real, or did the assembly collapse a repeat?

The assembly of A49 is 10 bp shorter than mdh_2 over the locus, and the missing
sequence contains a GGGG run, which short-read assemblers do collapse. Reads are
mapped to the assembly's own version of the region and the alignments are read
at the junction: a read that carries the 10 bp the assembly lacks shows them as
an insertion in its CIGAR. If most reads spanning the junction carry it, the
assembly collapsed it and the allele is not novel.
"""
import os, re, subprocess, sys
from pathlib import Path
from collections import Counter

ROOT = Path(os.environ.get('ROOT', Path.home() / 'CRKP'))
READS = Path(os.environ.get('READS', ROOT / 'reads'))
OUT = ROOT / '60_allele_check'
MM2 = os.environ.get('MINIMAP2', 'minimap2')
TGT = OUT / '_A49_mdh_target.fa'          # written by 59_verify_novel_alleles.py
R1 = READS / 'A49/1_Data/2_HQData/A49.HQ_R1.fq.gz'
R2 = READS / 'A49/1_Data/2_HQData/A49.HQ_R2.fq.gz'
JUNCTION = 1110                            # target coordinate of the insertion
WINDOW = 12                                # how far from it an indel still counts
MINQ = 30
CIG = re.compile(r'(\d+)([MIDNSHP=X])')

for p in (TGT, R1, R2):
    if not p.exists():
        sys.exit(f'missing: {p}  (run 59_verify_novel_alleles.py first)')

def events(cigar, rstart):
    """Indels in this read, as (kind, target position, length)."""
    rp, out = rstart, []
    for n, op in CIG.findall(cigar):
        n = int(n)
        if op in 'M=X':
            rp += n
        elif op == 'I':
            out.append(('ins', rp, n))
        elif op in 'DN':
            out.append(('del', rp, n)); rp += n
    return out

def spans(cigar, rstart, pos):
    """True if the read's aligned block covers pos with margin on both sides."""
    rp = rstart
    for n, op in CIG.findall(cigar):
        n = int(n)
        if op in 'M=XDN': rp += n
    return rstart + 5 <= pos <= rp - 5

print(f'target: {TGT}')
print('mapping A49 reads to the assembly version of the mdh region ...', flush=True)
proc = subprocess.Popen(
    [MM2, '-ax', 'sr', '--sam-hit-only', '--secondary=no', '-t', '4',
     str(TGT), str(R1), str(R2)],
    stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, bufsize=1 << 20)

spanning = 0
with_ins = Counter()     # insertion length -> reads
with_del = Counter()
clean = 0
for line in proc.stdout:
    if line[0] == '@': continue
    f = line.rstrip('\n').split('\t')
    if len(f) < 11: continue
    if int(f[1]) & 0x904 or int(f[4]) < MINQ: continue
    rstart, cig = int(f[3]) - 1, f[5]
    if not spans(cig, rstart, JUNCTION): continue
    spanning += 1
    ev = [(k, p, n) for k, p, n in events(cig, rstart)
          if abs(p - JUNCTION) <= WINDOW]
    if not ev:
        clean += 1
    for k, p, n in ev:
        (with_ins if k == 'ins' else with_del)[n] += 1
proc.wait()

print(f'\nreads spanning target {JUNCTION} at MAPQ>={MINQ}: {spanning}')
print(f'  aligned with no indel within {WINDOW} bp (agree with the assembly): {clean}')
print(f'  carrying an insertion the assembly lacks: {sum(with_ins.values())}'
      + (f'   by length {dict(sorted(with_ins.items()))}' if with_ins else ''))
print(f'  carrying a deletion: {sum(with_del.values())}'
      + (f'   by length {dict(sorted(with_del.items()))}' if with_del else ''))

if spanning:
    ins10 = sum(n for L, n in with_ins.items() if 8 <= L <= 12)
    f_clean, f_ins = clean / spanning, ins10 / spanning
    print()
    if f_ins >= 0.7:
        print(f'VERDICT: {100*f_ins:.0f}% of spanning reads carry the ~10 bp that the '
              'assembly lacks.\n  The assembly collapsed it. The mdh allele is NOT novel; '
              'A49 should be typed from\n  the read-supported sequence, most likely plain mdh_2 (ST65).')
    elif f_clean >= 0.9:
        print(f'VERDICT: {100*f_clean:.0f}% of spanning reads match the assembly with no indel.\n'
              '  The 10-bp deletion is real and read-supported: a genuine novel mdh allele,\n'
              '  and a frameshift worth reporting as such.')
    else:
        print(f'VERDICT: mixed ({100*f_clean:.0f}% clean, {100*f_ins:.0f}% with the insertion).\n'
              '  Neither call is safe from short reads here; do not report a novel ST on this basis.')
