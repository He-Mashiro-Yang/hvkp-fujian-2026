#!/usr/bin/env bash
# 08a - fetch a broad K. pneumoniae reference panel spanning many STs (one high-quality genome per ST)
# Usage: cd <project root> && bash scripts/08a_fetch_st_panel.sh [genomes per ST:1] [max STs:150]
set -eu
PER="${1:-1}"; MAXST="${2:-150}"
OUT="$(pwd)/15_panel"; mkdir -p "$OUT/genomes"
API="https://www.bv-brc.org/api/genome/"
F="genome_id,genome_name,mlst,isolation_country,collection_year,genome_status,contigs,contig_n50,genome_length,checkm_completeness,checkm_contamination"

if [ ! -s "$OUT/kp_all.tsv" ]; then
    echo "=== [1/3] fetching metadata for Complete-level K. pneumoniae genomes ==="
    curl -s --max-time 900 -H "Accept: text/tsv" \
      "${API}?and(eq(species,%22Klebsiella%20pneumoniae%22),eq(genome_status,Complete))&select(${F})&limit(100000)" \
      > "$OUT/kp_all.tsv"
else
    echo "=== [1/3] metadata already present, skipping ==="
fi
echo "    $(( $(wc -l < "$OUT/kp_all.tsv") - 1 )) records"

echo "=== [2/3] selecting one genome per ST ==="
python3 - "$OUT" "$PER" "$MAXST" <<'PY'
import sys,csv,re,collections,random
out,per,maxst=sys.argv[1],int(sys.argv[2]),int(sys.argv[3])
random.seed(42)
rows=list(csv.DictReader((l.replace('\r','') for l in open(f'{out}/kp_all.tsv')),delimiter='\t'))
q=lambda r,k:(r.get(k) or '').strip('"').strip()
def num(r,k):
    try: return float(q(r,k))
    except: return None
def st(r):
    m=re.search(r'\.(\d+)$', q(r,'mlst'))
    return m.group(1) if m else None
ok=[]
for r in rows:
    s=st(r)
    if not s: continue
    c=num(r,'contigs'); n=num(r,'contig_n50'); cm=num(r,'checkm_completeness'); ct=num(r,'checkm_contamination')
    if c is not None and c>10: continue
    if n is not None and n<1_000_000: continue
    if cm is not None and cm<98: continue
    if ct is not None and ct>5: continue
    ok.append((s,r))
by=collections.defaultdict(list)
for s,r in ok: by[s].append(r)
print(f'   qualifying genomes {len(ok)}, covering {len(by)} STs')
# ST23 itself is excluded (the search is for a donor, not for ST23)
by.pop('23',None)
order=sorted(by, key=lambda s:-len(by[s]))[:maxst]
sel=[]
for s in order:
    for r in random.sample(by[s],min(per,len(by[s]))): sel.append((s,r))
print(f'   selected {len(sel)} genomes covering {len(set(s for s,_ in sel))} STs')
with open(f'{out}/panel.tsv','w') as f:
    f.write('genome_id\tST\tcountry\tyear\tcontigs\n')
    for s,r in sel:
        f.write(f"{q(r,'genome_id')}\tST{s}\t{q(r,'isolation_country')}\t{q(r,'collection_year')}\t{q(r,'contigs')}\n")
open(f'{out}/panel_ids.txt','w').write('\n'.join(q(r,'genome_id') for _,r in sel)+'\n')
PY

echo "=== [3/3] downloading ==="
N=$(wc -l < "$OUT/panel_ids.txt" | tr -d ' '); i=0; ok=0; fail=0
while read -r gid; do
    [ -z "$gid" ] && continue
    i=$((i+1)); f="$OUT/genomes/${gid}.fna"
    if [ -s "$f" ] && [ "$(head -c 1 "$f")" = ">" ]; then ok=$((ok+1)); continue; fi
    url="https://www.bv-brc.org/api/genome_sequence/?eq(genome_id,${gid})&http_accept=application/dna+fasta&limit(10000)"
    if curl -fsSL --max-time 180 "$url" -o "$f" && [ -s "$f" ] && [ "$(head -c 1 "$f")" = ">" ]; then
        ok=$((ok+1))
    else rm -f "$f"; fail=$((fail+1)); fi
    [ $((i % 20)) -eq 0 ] && printf '    %d/%d  ok %d  failed %d\n' "$i" "$N" "$ok" "$fail"
    sleep 0.2
done < "$OUT/panel_ids.txt"
echo "done: ok ${ok}, failed ${fail}"
echo "directory: $OUT/genomes  $(du -sh "$OUT/genomes" | cut -f1)"
