#!/usr/bin/env bash
# 06h - download the four public ST1265 genomes and type them with the same Kleborate modules, for comparison with A53
set -e
PROJ="$(pwd)"; DIR="$PROJ/12_st1265"; LOGS="$PROJ/logs"
mkdir -p "$DIR/genomes" "$LOGS"

echo "=== [1/3] downloading ST1265 genomes ==="
IDS=$(awk -F'\t' 'NR>1{gsub(/"/,"",$1); print $1}' "$PROJ/09_public/bvbrc_ST1265.tsv")
for gid in $IDS; do
    f="$DIR/genomes/${gid}.fasta"
    if [ -s "$f" ] && [ "$(head -c 1 "$f")" = ">" ]; then echo "    $gid  already present"; continue; fi
    url="https://www.bv-brc.org/api/genome_sequence/?eq(genome_id,${gid})&http_accept=application/dna+fasta&limit(10000)"
    if curl -fsSL --max-time 180 "$url" -o "$f" && [ -s "$f" ] && [ "$(head -c 1 "$f")" = ">" ]; then
        echo "    $gid  OK  $(wc -c < "$f" | tr -d ' ') bytes"
    else
        rm -f "$f"; echo "    $gid  failed"
    fi
done
cp -f "$PROJ/genomes/A53.fasta" "$DIR/genomes/LOCAL_A53.fasta"
echo "    total $(ls "$DIR/genomes"/*.fasta | wc -l | tr -d ' ') genomes (including A53)"

echo "=== [2/3] Kleborate ==="
set +u; source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate kleb; set -u
kleborate -a "$DIR/genomes"/*.fasta -o "$DIR/kleborate" \
  -m general__contig_stats,general__species,kpsc__mlst,kpsc__kaptive,kpsc__virulence_score,kpsc__resistance_score,kpsc__resistance_gene_count,kpsc__amr,klebsiella__abst,klebsiella__ybst,klebsiella__smst,klebsiella__rmst,klebsiella__rmpa2,klebsiella__peg-344 \
  > "$LOGS/kleborate_st1265.log" 2>&1 || { echo "!! failed, see $LOGS/kleborate_st1265.log"; tail -20 "$LOGS/kleborate_st1265.log"; exit 1; }

echo "=== [3/3] key columns ==="
python3 - "$DIR" <<'PY'
import csv,sys,glob,os
d=sys.argv[1]
f=sorted(glob.glob(os.path.join(d,'kleborate','*_output.txt')))[0]
rows=list(csv.DictReader(open(f),delimiter='\t'))
cols=[('strain','strain'),('kpsc__mlst__ST','ST'),('kpsc__kaptive__K_locus','K_locus'),
      ('kpsc__kaptive__K_type','K_type'),('kpsc__virulence_score__virulence_score','vir'),
      ('kpsc__resistance_score__resistance_score','res'),
      ('kpsc__resistance_gene_count__num_resistance_genes','nARG'),
      ('klebsiella__abst__Aerobactin','iuc'),('klebsiella__smst__Salmochelin','iro'),
      ('klebsiella__rmst__RmpADC','rmp'),('klebsiella__rmst__rmp_lineage','rmp_lineage'),
      ('klebsiella__rmpa2__rmpA2','rmpA2'),('klebsiella__peg-344__peg-344','peg344'),
      ('klebsiella__ybst__Yersiniabactin','ybt')]
cols=[(k,h) for k,h in cols if k in rows[0]]
out=os.path.join(d,'ST1265_comparison.tsv')
with open(out,'w') as fh:
    fh.write('\t'.join(h for _,h in cols)+'\n')
    for r in rows: fh.write('\t'.join((r.get(k) or '-') for k,_ in cols)+'\n')
print(open(out).read())
print('wrote:',out)
PY
