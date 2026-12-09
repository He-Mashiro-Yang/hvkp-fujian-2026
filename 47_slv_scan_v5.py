#!/usr/bin/env python3
"""SLV replacement scan, version 5.

Changes from version 1, each addressing a defect found in the pilot:
  * every pair is tested in both directions and only concordant calls count,
    because in version 1 the answer depended on which ST supplied the reference
    (ST11 as reference gave 5/5 positive, its derivatives 0/6)
  * excess is judged window by window against the highest density any control
    genome reaches in that same window. A genome-wide percentile, tried in
    version 2, was set by prophage and capsule windows and came out at 9 to 21
    SNPs per kb, above the 5 to 6 SNPs per kb that a real replaced region
    carries, so it masked the signal; a fold change over the control median,
    used in version 1, collapsed wherever that median was zero
  * tracts separated by a short gap are merged, because a replaced region is
    not uniformly divergent and version 1 split the known ST258 event into
    eight pieces
  * window profiles are cached, so a reference reused across pairs is aligned
    once
  * coordinates are genome-wide. Earlier versions took the PAF target start
    directly as a chromosome position, but it is a position within a contig,
    so every contig of a draft reference was laid on top of the first and both
    the density profile and the locus positions were wrong. Each contig now
    carries a cumulative offset.
  * tracts do not cross contig boundaries. Contigs are concatenated in file
    order to give genome-wide coordinates, but that order is arbitrary, so a
    run of windows spanning a boundary would be an artefact of it.
  * all seven MLST loci are located, not only the differing one. The six shared
    loci are the control: asking whether the differing locus sits in a tract is
    uninformative on its own, because between distant STs the tracts can cover
    most of the chromosome and every locus falls inside one. The quantity that
    carries evidence is the difference between the two rates within a pair

Needs minimap2. Python standard library only.
"""
import csv, json, os, re, subprocess, sys, statistics as st
from pathlib import Path
from collections import defaultdict

ROOT = Path(os.environ.get('ROOT', Path.home() / 'CRKP'))
OUT = ROOT / '40_slv'
GEN = OUT / 'genomes'
CACHE = OUT / 'cache'; CACHE.mkdir(parents=True, exist_ok=True)
LOCI_DIR = ROOT / '12_st1265'
LOCI = ['gapA', 'infB', 'mdh', 'pgi', 'phoE', 'rpoB', 'tonB']
MM2 = os.environ.get('MINIMAP2', 'minimap2')

WIN = int(os.environ.get('WINDOW', 10000))
PCTL = float(os.environ.get('PCTL', 99))        # control percentile defining excess
FLOOR = float(os.environ.get('FLOOR', 0.001))   # 1 SNP per kb, absolute minimum
GAP = int(os.environ.get('GAP', 3))             # windows that may interrupt a tract
MIN_TRACT = int(os.environ.get('MIN_TRACT', 20000))
MIN_CONTROL = int(os.environ.get('MIN_CONTROL', 3))
CTRL_STAT = os.environ.get('CTRL_STAT', 'max')   # 'max' or 'pctl' per window

CS = re.compile(rb'([:*+\-~])([0-9]+|[acgtn]+)')


def contig_offsets(ref):
    """Name -> cumulative start, in the order the contigs appear in the file."""
    off, cur, name = {}, 0, None
    length = 0
    for line in ref.open():
        if line.startswith('>'):
            if name is not None:
                off[name] = cur; cur += length
            name = line[1:].split()[0]; length = 0
        else:
            length += len(line.strip())
    if name is not None:
        off[name] = cur; cur += length
    return off, cur


def check_minimap2():
    try:
        subprocess.run([MM2, '--version'], capture_output=True, check=True)
    except (FileNotFoundError, subprocess.CalledProcessError):
        sys.exit(f"minimap2 not found as '{MM2}'. Set MINIMAP2=/path/to/minimap2")


def profile(ref, qry, nwin, off):
    """SNPs and aligned bases per window for one query against one reference."""
    key = CACHE / f'{ref.stem}__{qry.stem}.v5.json'
    if key.exists():
        try:
            d = json.loads(key.read_text())
            if d.get('nwin') == nwin:
                return d['snps'], d['alen']
        except Exception:
            pass
    snps = [0] * nwin; alen = [0] * nwin
    p = subprocess.run([MM2, '-cx', 'asm20', '--cs', '-t', '3', str(ref), str(qry)],
                       capture_output=True)
    if p.returncode != 0:
        return None, None
    for line in p.stdout.split(b'\n'):
        f = line.split(b'\t')
        if len(f) < 9:
            continue
        try:
            pos = off.get(f[5].decode(), None)
            if pos is None:
                continue
            pos += int(f[7])
        except (ValueError, UnicodeDecodeError):
            continue
        cs = next((x[5:] for x in f[12:] if x.startswith(b'cs:Z:')), None)
        if cs is None:
            continue
        for op, val in CS.findall(cs):
            if op == b':':
                n = int(val); i, left = pos, n
                while left > 0:
                    w = i // WIN
                    take = min(left, (w + 1) * WIN - i)
                    if w < nwin: alen[w] += take
                    i += take; left -= take
                pos += n
            elif op == b'*':
                w = pos // WIN
                if w < nwin: snps[w] += 1; alen[w] += 1
                pos += 1
            elif op == b'-':
                pos += len(val)
    key.write_text(json.dumps({'nwin': nwin, 'snps': snps, 'alen': alen}))
    return snps, alen


def locus_window(ref, locus, allele, nwin, off):
    fa = LOCI_DIR / f'{locus}.fasta'
    if not fa.exists():
        return None
    seq, keep = [], False
    for line in fa.open():
        if line.startswith('>'):
            if keep: break
            keep = line.strip() == f'>{locus}_{allele}'
        elif keep:
            seq.append(line.strip())
    if not seq:
        return None
    tmp = OUT / f'_a_{locus}_{allele}.fa'
    tmp.write_text(f'>{locus}_{allele}\n' + ''.join(seq) + '\n')
    p = subprocess.run([MM2, '-cx', 'asm20', str(ref), str(tmp)], capture_output=True)
    tmp.unlink(missing_ok=True)
    best = None
    for line in p.stdout.split(b'\n'):
        f = line.split(b'\t')
        if len(f) < 11:
            continue
        try:
            base = off.get(f[5].decode(), None)
            if base is None:
                continue
            nm, rs, rend = int(f[9]), base + int(f[7]), base + int(f[8])
        except (ValueError, UnicodeDecodeError):
            continue
        if best is None or nm > best[0]:
            best = (nm, (rs + rend) // 2)
    return None if best is None else best[1] // WIN


def percentile(vals, q):
    if not vals:
        return None
    s = sorted(vals)
    k = (len(s) - 1) * q / 100
    lo, hi = int(k), min(int(k) + 1, len(s) - 1)
    return s[lo] + (s[hi] - s[lo]) * (k - lo)


def one_direction(ref_genomes, test_genomes, locus, prof_ref):
    """Returns dict for one direction, or None if it could not be run."""
    if len(ref_genomes) < MIN_CONTROL + 1 or not test_genomes:
        return None
    ref = ref_genomes[0]
    off, reflen = contig_offsets(ref)
    nwin = reflen // WIN + 1
    ctrl, test = [], []
    for q in ref_genomes[1:]:
        s, a = profile(ref, q, nwin, off)
        if s: ctrl.append((s, a))
    for q in test_genomes:
        s, a = profile(ref, q, nwin, off)
        if s: test.append((s, a))
    if len(ctrl) < MIN_CONTROL or not test:
        return None
    ok = lambda a, w: a[w] >= WIN * 0.5
    def med(group, w):
        v = [s[w] / a[w] for s, a in group if ok(a, w)]
        return st.median(v) if v else None
    def ctrl_upper(w):
        # upper bound of within-ST variation in this window: a window that is
        # variable inside the reference ST cannot count as excess divergence
        v = [s[w] / a[w] for s, a in ctrl if ok(a, w)]
        if not v:
            return None
        return max(v) if CTRL_STAT == 'max' else (percentile(v, PCTL) or 0)
    dt = [med(test, w) for w in range(nwin)]
    cu = [ctrl_upper(w) for w in range(nwin)]
    hot = [w for w in range(nwin)
           if dt[w] is not None and cu[w] is not None
           and dt[w] >= FLOOR and dt[w] > cu[w]]
    breaks = {v // WIN for v in off.values()}   # windows where a contig starts
    thr = round(st.median([c for c in cu if c is not None] or [0]), 6)
    tracts, cur = [], []
    for w in hot:
        crosses = cur and any(b in range(cur[-1] + 1, w + 1) for b in breaks)
        if cur and w - cur[-1] <= GAP + 1 and not crosses:
            cur.append(w)
        else:
            if cur: tracts.append(cur)
            cur = [w]
    if cur: tracts.append(cur)
    tracts = [t for t in tracts if (t[-1] - t[0] + 1) * WIN >= MIN_TRACT]
    inside = lambda w: next((t for t in tracts
                             if w is not None and t[0] <= w <= t[-1]), None)
    pos = {L: locus_window(ref, L, prof_ref[L], nwin, off) for L in LOCI}
    lw = pos[locus]
    hit = inside(lw)
    shared = [L for L in LOCI if L != locus]
    found = [L for L in shared if pos[L] is not None]
    n_shared_in = sum(1 for L in found if inside(pos[L]))
    return dict(ref=ref.name, ref_bp=reflen, n_control=len(ctrl), n_test=len(test),
                n_contigs=len(off), median_ctrl_upper=thr, locus_window=('' if lw is None else lw * WIN),
                n_tracts=len(tracts),
                tract_lengths=','.join(str((x[-1] - x[0] + 1) * WIN) for x in tracts),
                total_tract_bp=sum((t[-1] - t[0] + 1) for t in tracts) * WIN,
                tract_coverage=round(sum((t[-1] - t[0] + 1) for t in tracts) * WIN / reflen, 4),
                tract_bp_at_locus=((hit[-1] - hit[0] + 1) * WIN if hit else 0),
                n_shared_located=len(found), n_shared_in_tract=n_shared_in,
                call=('yes' if hit else ('no' if lw is not None else 'locus_not_found')))


def main():
    check_minimap2()
    pairs = list(csv.DictReader((OUT / 'slv_testable.tsv').open(), delimiter='\t'))
    prof = {r['ST']: {L: r[L] for L in LOCI}
            for r in csv.DictReader((ROOT / '12_st1265/profiles.tsv').open(), delimiter='\t')
            if all(r.get(L) for L in LOCI)}
    by_st = defaultdict(list)
    for f in sorted(GEN.glob('*.fna')):
        by_st[f.name.split('_')[0][2:]].append(f)
    # clonal complexes: connected components of SLV linkage among tested STs
    adj = defaultdict(set)
    for pr in pairs:
        adj[pr['st_a']].add(pr['st_b']); adj[pr['st_b']].add(pr['st_a'])
    comp, seen = {}, set()
    for st0 in adj:
        if st0 in seen: continue
        stack, members = [st0], []
        while stack:
            x = stack.pop()
            if x in seen: continue
            seen.add(x); members.append(x); stack.extend(adj[x] - seen)
        name = 'CC' + min(members, key=int)
        for m in members: comp[m] = name

    rows = []
    for k, pr in enumerate(pairs, 1):
        a, b, loc = pr['st_a'], pr['st_b'], pr['locus']
        fwd = one_direction(by_st.get(a, []), by_st.get(b, []), loc, prof.get(a, {}))
        rev = one_direction(by_st.get(b, []), by_st.get(a, []), loc, prof.get(b, {}))
        calls = [d['call'] for d in (fwd, rev) if d]
        if len(calls) < 2:
            verdict = 'untestable'
        elif calls[0] == calls[1] == 'yes':
            verdict = 'yes'
        elif calls[0] == calls[1] == 'no':
            verdict = 'no'
        else:
            verdict = 'discordant'
        row = dict(st_a=a, st_b=b, locus=loc, complex=comp.get(a, ''), verdict=verdict)
        for tag, d in (('fwd', fwd), ('rev', rev)):
            for f in ('call', 'tract_bp_at_locus', 'total_tract_bp', 'tract_coverage',
                      'n_tracts', 'tract_lengths', 'n_shared_located', 'n_shared_in_tract',
                      'n_contigs', 'n_control', 'n_test', 'median_ctrl_upper', 'ref'):
                row[f'{tag}_{f}'] = (d[f] if d else '')
        rows.append(row)
        print(f'[{k}/{len(pairs)}] ST{a}-ST{b} {loc} ({comp.get(a,"")}): {verdict}'
              f'  fwd={row["fwd_call"]} rev={row["rev_call"]}'
              f'  tract={row["fwd_tract_bp_at_locus"]}/{row["rev_tract_bp_at_locus"]}'
              f'  shared_in_tract={row["fwd_n_shared_in_tract"]}/{row["fwd_n_shared_located"]}'
              f'  cov={row["fwd_tract_coverage"]}')
    with (OUT / 'slv_scan_v5.tsv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
        w.writeheader(); w.writerows(rows)

    print('\n--- summary ---')
    # the evidence: differing locus in a tract vs the six shared loci, within pair
    import statistics as _st
    diffs, pos_d, pos_s, n_d, n_s = [], 0, 0, 0, 0
    for r in rows:
        for tag in ('fwd', 'rev'):
            if r[f'{tag}_call'] in ('yes', 'no') and r[f'{tag}_n_shared_located']:
                d = 1 if r[f'{tag}_call'] == 'yes' else 0
                sh = int(r[f'{tag}_n_shared_in_tract']); tot = int(r[f'{tag}_n_shared_located'])
                pos_d += d; n_d += 1; pos_s += sh; n_s += tot
                diffs.append(d - sh / tot)
    if n_d:
        print(f'  differing locus in a tract : {pos_d}/{n_d} = {100*pos_d/n_d:.0f}%')
        print(f'  shared loci in a tract     : {pos_s}/{n_s} = {100*pos_s/n_s:.0f}%')
        print(f'  per-direction difference   : median {_st.median(diffs):+.2f}, '
              f'mean {_st.mean(diffs):+.2f}')
        above = sum(1 for d in diffs if d > 0); below = sum(1 for d in diffs if d < 0)
        print(f'  directions where the differing locus is enriched: {above}, '
              f'depleted: {below}, tied: {len(diffs)-above-below}')
    cov = [float(r[f'{t2}_tract_coverage']) for r in rows for t2 in ('fwd', 'rev')
           if r[f'{t2}_tract_coverage']]
    if cov:
        print(f'  tract coverage of the chromosome: median {100*_st.median(cov):.0f}%')
    for v in ('yes', 'no', 'discordant', 'untestable'):
        n = sum(1 for r in rows if r['verdict'] == v)
        print(f'  {v:11s} {n:3d}')
    usable = [r for r in rows if r['verdict'] in ('yes', 'no')]
    if usable:
        y = sum(1 for r in usable if r['verdict'] == 'yes')
        print(f'  concordant pairs: {y}/{len(usable)} positive')
    # one pair per clonal complex, to remove the clonal-structure duplication
    firsts, bycc = [], defaultdict(list)
    for r in usable: bycc[r['complex']].append(r)
    for cc, rs in bycc.items():
        rs.sort(key=lambda r: (int(r['st_a']), int(r['st_b']))); firsts.append(rs[0])
    if firsts:
        y = sum(1 for r in firsts if r['verdict'] == 'yes')
        print(f'  one pair per complex: {y}/{len(firsts)} positive '
              f'({len(bycc)} complexes)')
    print(f'\nwritten: {OUT / "slv_scan_v5.tsv"}')


if __name__ == '__main__':
    main()
