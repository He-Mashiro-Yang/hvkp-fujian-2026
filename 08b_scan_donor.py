#!/usr/bin/env python3
"""08b - scan the ST panel for the donor lineage of the region replaced in A53."""
import mappy, glob, os, csv, re, sys
def rd(fn):
    d={};n=None;b=[]
    for ln in open(fn):
        if ln.startswith('>'):
            if n: d[n]=''.join(b)
            n=ln[1:].strip().split()[0]; b=[]
        else: b.append(ln.strip().upper())
    if n: d[n]=''.join(b)
    return d
q=list(rd('/tmp/A53_replaced_region.fasta').values())[0]; Q=len(q)
meta={r['genome_id']:r for r in csv.DictReader(open('15_panel/panel.tsv'),delimiter='\t')}
CS=re.compile(r'(:\d+|\*[a-z]{2}|\+[a-z]+|-[a-z]+)')
def dist(path):
    g=rd(path)
    idx=mappy.Aligner(seq='N'.join(g.values()),preset='asm10',n_threads=4)
    mism=bytearray(Q); cov=bytearray(Q)
    for h in idx.map(q,cs=True):
        if h.blen<2000: continue
        p=h.q_st; toks=CS.findall(h.cs)
        if h.strand<0: toks=toks[::-1]
        for t in toks:
            c=t[0]
            if c==':':
                n=int(t[1:])
                for i in range(p,min(p+n,Q)): cov[i]=1
                p+=n
            elif c=='*':
                if p<Q: cov[p]=1; mism[p]=1
                p+=1
            elif c=='+': p+=len(t)-1
    cc=sum(cov)
    return (sum(mism)/cc*1000 if cc else None), cc
res=[]
fs=sorted(glob.glob('15_panel/genomes/*.fna'))
for i,f in enumerate(fs,1):
    gid=os.path.basename(f).replace('.fna','')
    d,c=dist(f)
    if d is not None and c>300000:
        m=meta.get(gid,{})
        res.append((d,c,gid,m.get('ST','?'),m.get('country','?')))
    if i%25==0: print(f"  {i}/{len(fs)}",file=sys.stderr)
res.sort()
print(f"query {Q:,} bp, usable alignments {len(res)}/{len(fs)} genomes\n")
print(f"{'ST':10}{'genome':13}{'country':16}{'coverage':>10}{'SNP/kb':>9}")
for d,c,g,st,co in res[:20]: print(f"{st:10}{g:13}{co:16}{c:>10,}{d:>9.2f}")
print("   ...")
for d,c,g,st,co in res[-3:]: print(f"{st:10}{g:13}{co:16}{c:>10,}{d:>9.2f}")
import statistics as S
v=[d for d,_,_,_,_ in res]
print(f"\ndistribution: min {v[0]:.2f}  5th pct {v[len(v)//20]:.2f}  median {S.median(v):.2f}  max {v[-1]:.2f}")
