#!/bin/bash
# Pull every Klebsiella pneumoniae genome record from the BV-BRC Data API,
# with the fields the SLV survey needs. Paged, resumable.
set -u
ROOT="${ROOT:-$HOME/CRKP}"
OUT="$ROOT/50_global/bvbrc_kp_all.tsv"
mkdir -p "$(dirname "$OUT")"
FIELDS="genome_id,genome_name,mlst,isolation_country,collection_year,genome_status,contigs,contig_n50,genome_length,checkm_completeness,checkm_contamination"
STEP=5000
START=0
: > "$OUT.part"
while : ; do
    url="https://www.bv-brc.org/api/genome/?eq(taxon_id,573)&select(${FIELDS})&limit(${STEP},${START})&http_accept=text/tsv"
    tmp=$(mktemp)
    if ! curl -fsSL --max-time 300 "$url" -o "$tmp"; then
        echo "!! request failed at offset $START"; rm -f "$tmp"; exit 1
    fi
    n=$(( $(wc -l < "$tmp") - 1 ))
    [ "$n" -le 0 ] && { rm -f "$tmp"; break; }
    if [ "$START" -eq 0 ]; then cat "$tmp" >> "$OUT.part"; else tail -n +2 "$tmp" >> "$OUT.part"; fi
    rm -f "$tmp"
    START=$(( START + STEP ))
    printf "\rfetched %d records " "$START"
    [ "$n" -lt "$STEP" ] && break
    sleep 0.5
done
mv "$OUT.part" "$OUT"
printf "\ntotal rows: %s\n" "$(( $(wc -l < "$OUT") - 1 ))"
awk -F'\t' 'NR>1 && $3!="" {n++} END{print n" with an MLST call"}' "$OUT"
echo "written: $OUT"
