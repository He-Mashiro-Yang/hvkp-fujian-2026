#!/usr/bin/env python3
"""Generate ST / K-locus annotations with a simplified legend (singleton types merged into Other)"""
import csv, collections, os
P='.'; OUT=os.path.join(P,'06_itol'); os.makedirs(OUT,exist_ok=True)
kl={r['strain']:r for r in csv.DictReader(
    open(os.path.join(P,'02_typing','kleborate_key_columns.tsv')),delimiter='\t')}
strains=sorted(kl)

PAL=['#C0392B','#2874A6','#239B56','#B9770E','#7D3C98','#148F77','#D4AC0D','#1F618D']
GREY='#BFC9CA'

def build(field, transform, label, legend_title, fname, min_n=2):
    vals={s:transform(kl[s][field]) for s in strains}
    cnt=collections.Counter(vals.values())
    named=[v for v,c in cnt.most_common() if c>=min_n]
    col={v:PAL[i%len(PAL)] for i,v in enumerate(named)}
    n_other=sum(c for v,c in cnt.items() if c<min_n)
    n_types=sum(1 for v,c in cnt.items() if c<min_n)
    order=named+([f'Other ({n_types} types)'] if n_other else [])
    with open(os.path.join(OUT,fname),'w') as f:
        f.write('DATASET_COLORSTRIP\nSEPARATOR TAB\n')
        f.write(f'DATASET_LABEL\t{label}\nCOLOR\t#000000\n')
        f.write('STRIP_WIDTH\t25\nMARGIN\t4\nSHOW_STRIP_LABELS\t0\n')
        f.write(f'LEGEND_TITLE\t{legend_title}\n')
        f.write('LEGEND_SHAPES\t'+'\t'.join('1' for _ in order)+'\n')
        f.write('LEGEND_COLORS\t'+'\t'.join([col[v] for v in named]+([GREY] if n_other else []))+'\n')
        f.write('LEGEND_LABELS\t'+'\t'.join(order)+'\n')
        f.write('DATA\n')
        for s in strains:
            v=vals[s]
            f.write(f'{s}\t{col.get(v,GREY)}\t{v}\n')
    print(f'  {fname}: {len(named)} named categories {named}; remaining {n_types} categories, {n_other} isolates, merged into Other')

print('writing simplified-legend annotations:')
build('ST', lambda x: x.split('-')[0], 'Sequence type', 'ST', 'itol_01b_ST_simplified.txt')
build('K_locus', lambda x: x, 'Capsule (K) locus', 'K locus', 'itol_02b_Klocus_simplified.txt')
