#!/usr/bin/env python3
"""Stratified subsample of global ST23 genomes for tree building. Usage: python3 scripts/06b2_global_subsample.py [N_INTL] [N_CN]"""
import csv, sys, random, collections, os
N_INTL=int(sys.argv[1]) if len(sys.argv)>1 else 300
N_CN  =int(sys.argv[2]) if len(sys.argv)>2 else 100
random.seed(42)
rows=list(csv.DictReader((l.replace('\r','') for l in open('09_public/global_ST23_selected.tsv')),delimiter='\t'))
q=lambda r,k:(r.get(k) or '').strip('"').strip()
have={f[:-4] for f in os.listdir('09_public/genomes_global') if f.endswith('.fna')}
rows=[r for r in rows if q(r,'genome_id') in have]
cn=[r for r in rows if q(r,'isolation_country')=='China']
intl=[r for r in rows if q(r,'isolation_country')!='China']
print(f'available on disk: {len(rows)}  China {len(cn)}  international {len(intl)}')
by=collections.defaultdict(list)
for r in intl: by[q(r,'isolation_country') or 'Unknown'].append(r)
pool={k:random.sample(v,len(v)) for k,v in by.items()}
pick=[]
while len(pick)<N_INTL and any(pool.values()):
    for k in sorted(pool,key=lambda x:-len(pool[x])):
        if pool[k] and len(pick)<N_INTL: pick.append(pool[k].pop())
pick_cn=random.sample(cn,min(N_CN,len(cn)))
sel=pick+pick_cn
cc=collections.Counter(q(r,'isolation_country') or 'Unknown' for r in pick)
print(f'\nsubsample: international {len(pick)} from {len(cc)} countries   China {len(pick_cn)}   total {len(sel)}')
print('top 12 international:');
for k,v in cc.most_common(12): print(f'   {k:26} {v}')
with open('09_public/globalsub_ST23_selected.tsv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t'); w.writeheader(); w.writerows(sel)
open('09_public/globalsub_ST23_ids.txt','w').write('\n'.join(q(r,'genome_id') for r in sel)+'\n')
print('wrote 09_public/globalsub_ST23_{selected.tsv,ids.txt}')
