#!/usr/bin/env bash
# 06i - verify the global ST23 annotations with Mash distances and drop mislabelled genomes
# Usage: cd <project root> && bash scripts/06i_qc_st23.sh
set -eu
PROJ="$(pwd)"; OUT="$PROJ/11_mash"
set +u; source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate phylo; set -u
[ -s "$OUT/all.msh" ] || { echo "!! $OUT/all.msh not found; run 06f_mash_global.sh first"; exit 1; }

echo "=== Mash: all genomes vs NTUH-K2044 (ST23 reference) ==="
mash dist "$OUT/all.msh" "$PROJ/05_recomb/NTUH-K2044.fasta" > "$OUT/vs_NTUH.tsv"
echo "    $(wc -l < "$OUT/vs_NTUH.tsv" | tr -d ' ') records"

python3 - "$OUT" "$PROJ" <<'PY'
import sys,os,collections,csv
out,proj=sys.argv[1],sys.argv[2]
B=lambda p: os.path.basename(p).replace('.fna','').replace('.fasta','')
rows=[]
for ln in open(f'{out}/vs_NTUH.tsv'):
    p=ln.split('\t')
    if len(p)<3: continue
    rows.append((B(p[0]), float(p[2])))
rows=[(g,d) for g,d in rows if not g.startswith('NTUH')]
ds=sorted(d for _,d in rows)
n=len(ds)
print(f"\ndistance distribution (n={n}):")
for q in (0.5,0.75,0.9,0.95,0.98,0.99,1.0):
    print(f"   {int(q*100):3d}% : {ds[min(int(q*n),n-1)]:.4f}")
TH=0.005
bad=[(g,d) for g,d in rows if d>TH]
print(f"\nabove threshold {TH} (called non-ST23): {len(bad)} / {n}")
meta={}
src=f'{proj}/09_public/global_ST23_selected.tsv'
if os.path.exists(src):
    for r in csv.DictReader((l.replace('\r','') for l in open(src)),delimiter='\t'):
        meta[(r.get('genome_id') or '').strip('"')]=(r.get('isolation_country') or '?').strip('"')
c=collections.Counter(meta.get(g,'not in list') for g,_ in bad)
for k,v in c.most_common(): print(f"   {k:24} {v}")
good=[g for g,d in rows if d<=TH and not g.startswith('LOCAL')]
open(f'{proj}/09_public/global_ST23_verified_ids.txt','w').write('\n'.join(sorted(good))+'\n')
print(f"\npublic genomes passing verification: {len(good)}")
print(f"wrote: 09_public/global_ST23_verified_ids.txt")
PY
