#!/usr/bin/env bash
# 06f_mash_global.sh - Mash nearest-neighbour screen over the full set (807 public + 14 study)
# Usage: cd <project root> && bash scripts/06f_mash_global.sh
set -e
PROJ="$(pwd)"; OUT="$PROJ/11_mash"; LOGS="$PROJ/logs"
mkdir -p "$OUT/input" "$LOGS"
set +u; source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate phylo; set -u
command -v mash >/dev/null || { echo "!! mash not installed; run: conda install -n phylo -c bioconda mash -y"; exit 1; }

echo "=== [1/3] preparing input ==="
find "$OUT/input" -name '*.fna' -delete 2>/dev/null || true
c=0
for f in "$PROJ/09_public/genomes_global"/*.fna; do
    [ -s "$f" ] && ln -f "$f" "$OUT/input/$(basename "$f")" 2>/dev/null || cp "$f" "$OUT/input/$(basename "$f")"
    c=$((c+1))
done
m=0
for s in A11 A1159 A1168 A17 A33 A35 A48 A5 A54 A9 A927 A933 A957 A53; do
    if [ -s "$PROJ/genomes/$s.fasta" ]; then
        cp "$PROJ/genomes/$s.fasta" "$OUT/input/LOCAL_${s}.fna"; m=$((m+1))
    fi
done
echo "    public $c   study $m   total $(ls "$OUT/input"/*.fna | wc -l | tr -d ' ')"

echo "=== [2/3] Mash sketch (k=21, s=50000) ==="
ls "$OUT/input"/*.fna > "$OUT/filelist.txt"
mash sketch -k 21 -s 50000 -p 6 -l "$OUT/filelist.txt" -o "$OUT/all" > "$LOGS/mash.log" 2>&1

echo "=== [3/3] distances: 14 study isolates vs the full set ==="
: > "$OUT/local_vs_all.tsv"
for s in A11 A1159 A1168 A17 A33 A35 A48 A5 A54 A9 A927 A933 A957 A53; do
    mash dist -p 6 "$OUT/all.msh" "$OUT/input/LOCAL_${s}.fna" >> "$OUT/local_vs_all.tsv"
done
echo "done: $OUT/local_vs_all.tsv  ($(wc -l < "$OUT/local_vs_all.tsv" | tr -d ' ') lines)"
