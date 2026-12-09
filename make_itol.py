#!/usr/bin/env python3
"""Generate iTOL annotation files from the typing results -> 06_itol/"""
import csv, re, os, collections
P='.'
K=os.path.join(P,'02_typing','kleborate_key_columns.tsv')
OUT=os.path.join(P,'06_itol'); os.makedirs(OUT,exist_ok=True)
S=lambda f: re.sub(r'\.fasta$','',f.split('/')[-1])

kl={r['strain']:r for r in csv.DictReader(open(K),delimiter='\t')}
strains=sorted(kl)

def load(fn):
    p=os.path.join(P,'02_typing',fn)
    d=collections.defaultdict(set)
    if os.path.exists(p):
        for r in csv.DictReader(open(p),delimiter='\t'):
            d[S(r['#FILE'])].add(r['GENE'])
    return d
vf=load('vfdb.tsv'); pl=load('plasmidfinder.tsv'); rf=load('resfinder.tsv')
INTRINSIC=re.compile(r'^(OqxA|OqxB|fosA|blaSHV|blaOKP)')

PAL=['#C0392B','#2874A6','#239B56','#B9770E','#7D3C98','#148F77','#CB4335','#1F618D',
     '#196F3D','#9A7D0A','#633974','#117A65','#E59866','#85929E','#5D6D7E','#A569BD',
     '#48C9B0','#F4D03F','#EC7063','#5499C7','#52BE80','#AF7AC5']

def colorstrip(name,mapping,legend_title,fname,width=25):
    vals=sorted(set(mapping.values()), key=lambda x:(-sum(1 for v in mapping.values() if v==x), str(x)))
    col={v:PAL[i%len(PAL)] for i,v in enumerate(vals)}
    with open(os.path.join(OUT,fname),'w') as f:
        f.write('DATASET_COLORSTRIP\nSEPARATOR TAB\n')
        f.write(f'DATASET_LABEL\t{name}\nCOLOR\t#000000\n')
        f.write(f'STRIP_WIDTH\t{width}\nMARGIN\t4\nSHOW_STRIP_LABELS\t0\n')
        f.write(f'LEGEND_TITLE\t{legend_title}\n')
        f.write('LEGEND_SHAPES\t'+'\t'.join('1' for _ in vals)+'\n')
        f.write('LEGEND_COLORS\t'+'\t'.join(col[v] for v in vals)+'\n')
        f.write('LEGEND_LABELS\t'+'\t'.join(str(v) for v in vals)+'\n')
        f.write('DATA\n')
        for s,v in sorted(mapping.items()):
            f.write(f'{s}\t{col[v]}\t{v}\n')
    return fname

# 1) ST
st={s:kl[s]['ST'].split('-')[0] for s in strains}
colorstrip('Sequence type',st,'ST','itol_01_ST.txt')

# 2) K locus
kloc={s:kl[s]['K_locus'] for s in strains}
colorstrip('Capsule (K) locus',kloc,'K locus','itol_02_Klocus.txt')

# 3) virulence score - colour gradient strip
vs={s:int(kl[s]['virulence_score']) for s in strains}
grad={0:'#F2F3F4',1:'#FCF3CF',3:'#F9E79F',4:'#F5B041',5:'#C0392B'}
with open(os.path.join(OUT,'itol_03_virulence_score.txt'),'w') as f:
    f.write('DATASET_COLORSTRIP\nSEPARATOR TAB\nDATASET_LABEL\tVirulence score\nCOLOR\t#C0392B\n')
    f.write('STRIP_WIDTH\t25\nMARGIN\t4\nSHOW_STRIP_LABELS\t1\nSTRIP_LABEL_SIZE_FACTOR\t0.6\n')
    f.write('LEGEND_TITLE\tKleborate virulence score\n')
    ks=sorted(grad)
    f.write('LEGEND_SHAPES\t'+'\t'.join('1' for _ in ks)+'\n')
    f.write('LEGEND_COLORS\t'+'\t'.join(grad[k] for k in ks)+'\n')
    f.write('LEGEND_LABELS\t'+'\t'.join(str(k) for k in ks)+'\n')
    f.write('DATA\n')
    for s in strains: f.write(f'{s}\t{grad[vs[s]]}\t{vs[s]}\n')

# 4) virulence loci - binary matrix
def has(s,g): return g in vf.get(s,set())
loci=[('iuc',lambda s: all(has(s,g) for g in ('iucA','iucB','iucC','iucD'))),
      ('iro',lambda s: all(has(s,g) for g in ('iroB','iroC','iroD','iroN'))),
      ('ybt',lambda s: has(s,'irp1') and has(s,'irp2')),
      ('clb',lambda s: has(s,'clbA') and has(s,'clbB')),
      ('rmpA',lambda s: has(s,'rmpA')),
      ('rmpA2',lambda s: kl[s]['rmpA2'] not in ('-','')),
      ('peg-344',lambda s: kl[s]['peg344'].startswith('present'))]
with open(os.path.join(OUT,'itol_04_virulence_loci.txt'),'w') as f:
    f.write('DATASET_BINARY\nSEPARATOR TAB\nDATASET_LABEL\tVirulence loci\nCOLOR\t#C0392B\n')
    f.write('FIELD_SHAPES\t'+'\t'.join('2' for _ in loci)+'\n')
    f.write('FIELD_LABELS\t'+'\t'.join(n for n,_ in loci)+'\n')
    f.write('FIELD_COLORS\t'+'\t'.join(['#C0392B','#E74C3C','#884EA0','#2E86C1','#148F77','#16A085','#B9770E'])+'\n')
    f.write('SHOW_LABELS\t1\nMARGIN\t10\nDATA\n')
    for s in strains:
        f.write(s+'\t'+'\t'.join('1' if fn(s) else '0' for _,fn in loci)+'\n')

# 5) plasmid replicons - binary matrix (those seen in >=3 isolates)
cnt=collections.Counter(g for s in strains for g in pl.get(s,set()))
reps=[g for g,c in cnt.most_common() if c>=3]
with open(os.path.join(OUT,'itol_05_plasmid_replicons.txt'),'w') as f:
    f.write('DATASET_BINARY\nSEPARATOR TAB\nDATASET_LABEL\tPlasmid replicons\nCOLOR\t#2874A6\n')
    f.write('FIELD_SHAPES\t'+'\t'.join('1' for _ in reps)+'\n')
    f.write('FIELD_LABELS\t'+'\t'.join(r.split('_')[0] for r in reps)+'\n')
    f.write('FIELD_COLORS\t'+'\t'.join(PAL[i%len(PAL)] for i in range(len(reps)))+'\n')
    f.write('SHOW_LABELS\t1\nMARGIN\t10\nDATA\n')
    for s in strains:
        f.write(s+'\t'+'\t'.join('1' if r in pl.get(s,set()) else '0' for r in reps)+'\n')

# 6) number of acquired resistance genes - bar chart
with open(os.path.join(OUT,'itol_06_amr_count.txt'),'w') as f:
    f.write('DATASET_SIMPLEBAR\nSEPARATOR TAB\nDATASET_LABEL\tAcquired AMR genes\nCOLOR\t#1F618D\n')
    f.write('WIDTH\t150\nMARGIN\t10\nDATASET_SCALE\t0\t5\t10\t15\t20\nDATA\n')
    for s in strains:
        n=len([g for g in rf.get(s,set()) if not INTRINSIC.match(g)])
        f.write(f'{s}\t{n}\n')

# 7) labels: isolate + ST + K type
with open(os.path.join(OUT,'itol_07_labels.txt'),'w') as f:
    f.write('LABELS\nSEPARATOR TAB\nDATA\n')
    for s in strains:
        f.write(f'{s}\t{s} | {kl[s]["ST"]} | {kl[s]["K_type"]}\n')

print('done; files written:')
for fn in sorted(os.listdir(OUT)): print('  06_itol/'+fn)
