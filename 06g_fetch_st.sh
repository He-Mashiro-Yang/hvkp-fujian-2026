#!/usr/bin/env bash
# 06g_fetch_st.sh - fetch global K. pneumoniae genome metadata for a given ST
# Usage: cd <project root> && bash scripts/06g_fetch_st.sh 1265
set -e
ST="${1:?Usage: bash scripts/06g_fetch_st.sh <ST number>}"
OUT="$(pwd)/09_public"; mkdir -p "$OUT"
API="https://www.bv-brc.org/api/genome/"
F="genome_id,genome_name,strain,mlst,isolation_country,geographic_location,collection_year,isolation_source,genome_status,genome_quality,contigs,contig_n50,genome_length,checkm_completeness,checkm_contamination,assembly_accession"
Q="and(eq(species,%22Klebsiella%20pneumoniae%22),or(eq(mlst,%22MLST.klebsiella.${ST}%22),eq(mlst,%22MLST.Klebsiella_pneumoniae.${ST}%22)))"

echo "=== querying global ST${ST} ==="
curl -s --max-time 600 -H "Accept: text/tsv" "${API}?${Q}&select(${F})&limit(100000)" > "$OUT/bvbrc_ST${ST}.tsv"
N=$(( $(wc -l < "$OUT/bvbrc_ST${ST}.tsv") - 1 ))
echo "total ST${ST} genomes: $N"
[ "$N" -lt 1 ] && { echo "(no ST${ST} genome in the public set)"; exit 0; }

echo ""
echo "=== country distribution ==="
awk -F'\t' 'NR>1{gsub(/"/,"",$5); print ($5==""?"(not stated)":$5)}' "$OUT/bvbrc_ST${ST}.tsv" | sort | uniq -c | sort -rn
echo ""
echo "=== year distribution ==="
awk -F'\t' 'NR>1{gsub(/"/,"",$7); print ($7==""?"(not stated)":$7)}' "$OUT/bvbrc_ST${ST}.tsv" | sort | uniq -c
echo ""
echo "=== records ==="
awk -F'\t' 'NR==1{print "genome_id\tstrain\tcountry\tlocation\tyear\tsource\tstatus\tcontigs"} NR>1{gsub(/"/,"");print $1"\t"$3"\t"$5"\t"$6"\t"$7"\t"$8"\t"$9"\t"$11}' "$OUT/bvbrc_ST${ST}.tsv" | column -t -s$'\t' | head -60
echo ""
echo "wrote: $OUT/bvbrc_ST${ST}.tsv"
