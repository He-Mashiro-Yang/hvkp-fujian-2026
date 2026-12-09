#!/usr/bin/env bash
# ============================================================
# 06c_download.sh - download genomes through the BV-BRC Data API
#   ftp.bvbrc.org is no longer reachable; the API dna+fasta endpoint is used instead
# Usage: cd <project root> && bash scripts/06c_download.sh [china|global]
# Resumable: files already present and passing the size/format check are skipped
# ============================================================
set -u
TAG="${1:-china}"
OUT="$(pwd)/09_public"; DIR="$OUT/genomes_${TAG}"
IDS="$OUT/${TAG}_ST23_ids.txt"
FAIL="$OUT/failed_${TAG}.txt"
mkdir -p "$DIR"
[ -s "$IDS" ] || { echo "Error: $IDS not found"; exit 1; }
: > "$FAIL"

N=$(wc -l < "$IDS" | tr -d ' ')
echo "=========================================="
echo " source: BV-BRC Data API  (genome_sequence)"
echo " target: $DIR"
echo " count : $N"
echo "=========================================="
i=0; ok=0; skip=0; fail=0; START=$(date +%s)

while read -r gid; do
    gid=$(printf '%s' "$gid" | tr -d '[:space:]')
    [ -z "$gid" ] && continue
    i=$((i+1)); f="$DIR/${gid}.fna"
    if [ -s "$f" ] && [ "$(wc -c < "$f" | tr -d ' ')" -gt 1000000 ] && [ "$(head -c 1 "$f")" = ">" ]; then
        skip=$((skip+1)); ok=$((ok+1))
    else
        url="https://www.bv-brc.org/api/genome_sequence/?eq(genome_id,${gid})&http_accept=application/dna+fasta&limit(10000)"
        if curl -fsSL --max-time 180 "$url" -o "$f" 2>/dev/null \
           && [ -s "$f" ] && [ "$(head -c 1 "$f")" = ">" ] \
           && [ "$(wc -c < "$f" | tr -d ' ')" -gt 1000000 ]; then
            ok=$((ok+1))
        else
            rm -f "$f" 2>/dev/null
            fail=$((fail+1)); echo "$gid" >> "$FAIL"
        fi
        sleep 0.2
    fi
    if [ $((i % 10)) -eq 0 ]; then
        el=$(( $(date +%s) - START ))
        eta=$(( i>0 ? el*(N-i)/i/60 : 0 ))
        printf '  %3d/%d  ok %d  failed %d   elapsed %d min  eta %d min\n' \
               "$i" "$N" "$ok" "$fail" "$((el/60))" "$eta"
    fi
done < "$IDS"

echo ""
echo "=== done ==="
echo "ok ${ok} (skipped ${skip} already present), failed $fail"
echo "directory size: $(du -sh "$DIR" 2>/dev/null | cut -f1)"
[ "$fail" -gt 0 ] && echo "failure list: ${FAIL} (re-run this script to resume)"
exit 0
