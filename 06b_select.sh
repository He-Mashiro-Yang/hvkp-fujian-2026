#!/usr/bin/env bash
# ============================================================
# 06b_select.sh - select high-quality ST23 genomes from the metadata (both MLST spellings)
# Usage: cd <project root> && bash scripts/06b_select.sh [china|global]
# ============================================================
set -e
TAG="${1:-china}"
OUT="$(pwd)/09_public"
SRC="$OUT/bvbrc_${TAG}_all.tsv"
[ -s "$SRC" ] || { echo "Error: ${SRC} not found; run 06a first"; exit 1; }

python3 - "$SRC" "$OUT" "$TAG" <<'PY'
import sys, csv, collections
src,out,tag = sys.argv[1], sys.argv[2], sys.argv[3]
rows=list(csv.DictReader(open(src),delimiter='\t'))
q=lambda r,k:(r.get(k) or '').strip('"').strip()
def num(r,k):
    try: return float(q(r,k))
    except: return None

st23=[r for r in rows if q(r,'mlst').lower() in ('mlst.klebsiella.23','mlst.klebsiella_pneumoniae.23')]
print(f'total ST23 (both spellings merged): {len(st23)}')
c=collections.Counter(q(r,'mlst') for r in st23)
for k,v in c.most_common(): print(f'   {k}: {v}')

CRIT=[('contigs',   lambda v: v is not None and v<=200,  'contig <=200'),
      ('contig_n50',lambda v: v is not None and v>=50000,'N50 >=50 kb'),
      ('checkm_completeness', lambda v: v is None or v>=98, 'completeness >=98%'),
      ('checkm_contamination',lambda v: v is None or v<=5,  'contamination <=5%')]
print('\nfilters applied in order:')
keep=st23
for k,fn,desc in CRIT:
    before=len(keep); keep=[r for r in keep if fn(num(r,k))]
    print(f'   {desc:20} {before} -> {len(keep)}  (removed {before-len(keep)})')

print(f'\nfinal set: {len(keep)} genomes')
yr=collections.Counter(q(r,'collection_year') for r in keep if q(r,'collection_year').isdigit())
print('collection years:', ' '.join(f'{y}:{n}' for y,n in sorted(yr.items())))
stat=collections.Counter(q(r,'genome_status') for r in keep)
print('assembly status:', dict(stat))

with open(f'{out}/{tag}_ST23_selected.tsv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t'); w.writeheader(); w.writerows(keep)
with open(f'{out}/{tag}_ST23_ids.txt','w') as f:
    for r in keep: f.write(q(r,'genome_id')+'\n')
print(f'\nwrote:\n  {out}/{tag}_ST23_selected.tsv\n  {out}/{tag}_ST23_ids.txt')
PY
