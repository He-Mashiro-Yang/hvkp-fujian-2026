#!/usr/bin/env python3
"""Read-level support for the four inexact MLST allele calls.

Each of the four isolates typed as a novel single-locus variant rests on one
allele that Kleborate could not match exactly, called from a short-read draft
assembly. An assembly error at such a position would invent a sequence type,
so each difference is checked against the reads themselves: the locus is cut
out of the isolate's own assembly with its flanks, every read is mapped back to
that piece, and the base composition and quality at each differing position are
counted directly from the alignments.

Needs minimap2 only; the SAM is parsed here, so samtools is not required.
"""
import gzip, os, re, subprocess, sys
from pathlib import Path
from collections import Counter

ROOT = Path(os.environ.get('ROOT', Path.home() / 'CRKP'))
READS = Path(os.environ.get('READS', ROOT / 'reads'))
GEN = ROOT / 'genomes'
LOCI_DIR = ROOT / '12_st1265'
OUT = ROOT / '60_allele_check'; OUT.mkdir(exist_ok=True)
MM2 = os.environ.get('MINIMAP2', 'minimap2')
PAD = 1000          # flank kept around the locus so read pairs map properly
MINQ = 30           # minimum mapping quality
MINBQ = 20          # minimum base quality to count a base

# isolate, locus, the nearest known allele Kleborate reported, read prefix
CASES = [
    ('A1159', 'tonB', '12', 'A1159/1_Data/2_HQData/A1159.HQ'),
    ('A37',   'infB', '1',  'A40/A37/1_Data/2_HQData/A37.HQ'),
    ('A49',   'mdh',  '2',  'A49/1_Data/2_HQData/A49.HQ'),
    ('A7',    'pgi',  '16', 'A7/1_Data/2_HQData/A7.HQ'),
]
CS = re.compile(rb'([:*+\-~])([0-9]+|[acgtn]+)')
CIG = re.compile(r'(\d+)([MIDNSHP=X])')


def read_fasta(p):
    seqs, name, buf = {}, None, []
    op = gzip.open if str(p).endswith('.gz') else open
    for line in op(p, 'rt'):
        if line.startswith('>'):
            if name: seqs[name] = ''.join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name: seqs[name] = ''.join(buf)
    return seqs


def allele_seq(locus, num):
    return read_fasta(LOCI_DIR / f'{locus}.fasta').get(f'{locus}_{num}')


def run(cmd, **kw):
    return subprocess.run(cmd, capture_output=True, **kw)


def best_hit(paf):
    best = None
    for line in paf.split(b'\n'):
        f = line.split(b'\t')
        if len(f) < 12: continue
        try:
            nm = int(f[9])
        except ValueError:
            continue
        if best is None or nm > best[0]:
            best = (nm, f[5].decode(), int(f[7]), int(f[8]), f[4].decode(),
                    next((x[5:] for x in f[12:] if x.startswith(b'cs:Z:')), b''))
    return best


def variants_from_cs(cs, start):
    """Substitutions and indels in target coordinates, from a cs tag."""
    pos, out = start, []
    for op, val in CS.findall(cs):
        if op == b':':
            pos += int(val)
        elif op == b'*':
            out.append(('sub', pos, val[:1].decode().upper(), val[1:2].decode().upper()))
            pos += 1
        elif op == b'-':
            out.append(('del', pos, val.decode().upper(), ''))
            pos += len(val)
        elif op == b'+':
            out.append(('ins', pos, '', val.decode().upper()))
    return out


def base_at(cigar, qseq, qual, rstart, target):
    """Base and quality in one read at one target position, or None."""
    rp, qp = rstart, 0
    for n, op in CIG.findall(cigar):
        n = int(n)
        if op in 'M=X':
            if rp <= target < rp + n:
                i = qp + (target - rp)
                return qseq[i], ord(qual[i]) - 33
            rp += n; qp += n
        elif op in 'IS':
            qp += n
        elif op in 'DN':
            if rp <= target < rp + n:
                return '-', 99          # deletion in the read
            rp += n
        elif op == 'H':
            pass
    return None


print(f'minimap2: {MM2}')
if run([MM2, '--version']).returncode != 0:
    sys.exit(f"minimap2 not found as '{MM2}'. Set MINIMAP2=/path/to/minimap2")
print(f'reads under: {READS}\n')

report = []
for iso, locus, near, prefix in CASES:
    print('=' * 68)
    print(f'{iso}: {locus}, nearest known allele {locus}_{near}')
    asm = GEN / f'{iso}.fasta'
    r1, r2 = READS / f'{prefix}_R1.fq.gz', READS / f'{prefix}_R2.fq.gz'
    for p in (asm, r1, r2):
        if not p.exists():
            print(f'  MISSING: {p}'); break
    else:
        seq = allele_seq(locus, near)
        if not seq:
            print(f'  allele {locus}_{near} not in {LOCI_DIR}/{locus}.fasta'); continue
        af = OUT / f'_{iso}_{locus}.fa'
        af.write_text(f'>{locus}_{near}\n{seq}\n')

        hit = best_hit(run([MM2, '-cx', 'asm20', '--cs', str(asm), str(af)]).stdout)
        if not hit:
            print('  the allele does not align to this assembly'); continue
        nm, contig, ts, te, strand, _ = hit
        contigs = read_fasta(asm)
        lo, hi = max(0, ts - PAD), min(len(contigs[contig]), te + PAD)
        tgt = OUT / f'_{iso}_{locus}_target.fa'
        tgt.write_text(f'>target\n{contigs[contig][lo:hi]}\n')
        print(f'  locus found on {contig}:{ts}-{te} ({strand}); '
              f'target piece {hi-lo} bp with {PAD} bp flanks')

        hit2 = best_hit(run([MM2, '-cx', 'asm20', '--cs', str(tgt), str(af)]).stdout)
        if not hit2:
            print('  could not re-align the allele to the extracted piece'); continue
        var = variants_from_cs(hit2[5], hit2[2])
        if not var:
            print('  no difference from the known allele in this assembly '
                  '- the inexact call is not reproduced here')
            report.append((iso, locus, near, 'no difference found', '', '', ''))
            continue
        print(f'  differences from {locus}_{near}: ' +
              ', '.join(f'{k} at target {p}' + (f' {a}>{b}' if k == 'sub' else f' {a or b}')
                        for k, p, a, b in var))

        want = {p for _, p, _, _ in var}
        pile = {p: Counter() for p in want}
        depth = {p: 0 for p in want}
        print('  mapping reads to the extracted piece ...', flush=True)
        proc = subprocess.Popen(
            [MM2, '-ax', 'sr', '--sam-hit-only', '--secondary=no', '-t', '4',
             str(tgt), str(r1), str(r2)],
            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, bufsize=1 << 20)
        nread = 0
        for line in proc.stdout:
            if line[0] == '@': continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 11: continue
            flag, mapq = int(f[1]), int(f[4])
            if flag & 0x904 or mapq < MINQ: continue
            nread += 1
            rstart, cig, qseq, qual = int(f[3]) - 1, f[5], f[9], f[10]
            for p in want:
                r = base_at(cig, qseq, qual, rstart, p)
                if r is None: continue
                b, q = r
                depth[p] += 1
                if q >= MINBQ: pile[p][b] += 1
        proc.wait()
        print(f'  {nread} reads mapped at MAPQ>={MINQ}')
        for kind, p, a, b in var:
            c = pile[p]; tot = sum(c.values())
            if tot == 0:
                print(f'    target {p}: no reads of quality at this position'); continue
            top, n = c.most_common(1)[0]
            exp = b if kind == 'sub' else None
            frac = n / tot
            agree = (top == exp) if exp else None
            verdict = ('supported' if agree and frac >= 0.9 else
                       'NOT supported' if agree is False else
                       'ambiguous' if agree else 'indel, inspect')
            print(f'    target {p}: depth {tot} (MAPQ+BQ filtered), '
                  f'{dict(c.most_common(4))}, assembly says {b or "del"} -> {verdict}')
            report.append((iso, locus, near, kind, p, f'{dict(c.most_common(4))}', verdict))
        af.unlink(missing_ok=True)
    print()

print('=' * 68)
print('summary')
for row in report:
    print('  ' + '  '.join(str(x) for x in row))
import csv as _csv
with (OUT / 'allele_read_support.tsv').open('w', newline='') as f:
    w = _csv.writer(f, delimiter='\t')
    w.writerow(['isolate', 'locus', 'nearest_allele', 'kind', 'target_pos',
                'base_counts', 'verdict'])
    w.writerows(report)
print(f"\nwritten: {OUT / 'allele_read_support.tsv'}")
