#!/usr/bin/env bash
# 06j - independently verify the true ST of 42 suspect genomes with Kleborate
# Usage: cd <project root> && bash scripts/06j_verify_suspects.sh
set -eu
PROJ="$(pwd)"; DIR="$PROJ/14_verify"; LOGS="$PROJ/logs"
mkdir -p "$DIR/genomes" "$LOGS"
n=0
while read -r g; do
    [ -z "$g" ] && continue
    for src in "$PROJ/09_public/genomes_global/$g.fna" "$PROJ/09_public/genomes_china/$g.fna"; do
        if [ -s "$src" ] && [ ! -e "$DIR/genomes/$g.fasta" ]; then
            cp "$src" "$DIR/genomes/$g.fasta"; n=$((n+1)); break
        fi
    done
done < "$PROJ/09_public/suspect_ids.txt"
echo "=== prepared $(ls "$DIR/genomes"/*.fasta | wc -l | tr -d ' ') genomes, ${n} newly copied ==="

set +u; source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate kleb; set -u
echo "=== Kleborate (about 1 h) ==="
kleborate -a "$DIR/genomes"/*.fasta -o "$DIR/kleborate" \
  -m general__contig_stats,general__species,kpsc__mlst,kpsc__kaptive,kpsc__virulence_score \
  > "$LOGS/kleborate_verify.log" 2>&1 || { echo "!! failed"; tail -20 "$LOGS/kleborate_verify.log"; exit 1; }

echo "=== results ==="
python3 - "$DIR" <<'PY'
import csv,sys,glob,os,collections
d=sys.argv[1]
f=sorted(glob.glob(os.path.join(d,'kleborate','*_output.txt')))[0]
rows=list(csv.DictReader(open(f),delimiter='\t'))
k_st='kpsc__mlst__ST'; k_sp='general__species__species'; k_kl='kpsc__kaptive__K_locus'
out=os.path.join(d,'verified_ST.tsv')
with open(out,'w') as fh:
    fh.write('genome\tspecies\tST_kleborate\tK_locus\n')
    for r in rows:
        fh.write(f"{r['strain']}\t{r.get(k_sp,'-')}\t{r.get(k_st,'-')}\t{r.get(k_kl,'-')}\n")
c=collections.Counter(r.get(k_st,'-') for r in rows)
s=collections.Counter(r.get(k_sp,'-') for r in rows)
print('\nST distribution:')
for k,v in c.most_common(): print(f'   {k:20} {v}')
print('\nspecies:')
for k,v in s.most_common(): print(f'   {k:36} {v}')
print(f'\nwrote: {out}')
PY
