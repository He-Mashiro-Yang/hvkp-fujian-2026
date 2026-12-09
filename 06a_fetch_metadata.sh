#!/usr/bin/env bash
# ============================================================
# 06a_fetch_metadata.sh - BV-BRC metadata for public K. pneumoniae genomes (ST23 selection)
# Usage: cd <project root> && bash scripts/06a_fetch_metadata.sh [China|all]
# ============================================================
set -e
SCOPE="${1:-China}"
OUT="$(pwd)/09_public"; mkdir -p "$OUT"
API="https://www.bv-brc.org/api/genome/"
F="genome_id,genome_name,strain,mlst,isolation_country,geographic_location,collection_year,isolation_source,genome_status,genome_quality,contigs,contig_n50,genome_length,checkm_completeness,checkm_contamination,assembly_accession"

if [ "$SCOPE" = "all" ]; then
    # the global set is too large to pull whole; query ST23 directly (both MLST spellings)
    Q="and(eq(species,%22Klebsiella%20pneumoniae%22),or(eq(mlst,%22MLST.klebsiella.23%22),eq(mlst,%22MLST.Klebsiella_pneumoniae.23%22)))"; TAG=global
else
    Q="and(eq(species,%22Klebsiella%20pneumoniae%22),eq(isolation_country,China))"; TAG=china
fi

echo "=== querying BV-BRC (scope: $SCOPE) ==="
curl -s --max-time 600 -H "Accept: text/tsv" \
  "${API}?${Q}&select(${F})&limit(100000)" > "$OUT/bvbrc_${TAG}_all.tsv"
N=$(( $(wc -l < "$OUT/bvbrc_${TAG}_all.tsv") - 1 ))
echo "total K. pneumoniae genomes: $N"
[ "$N" -lt 1 ] && { echo "!! query failed"; head -3 "$OUT/bvbrc_${TAG}_all.tsv"; exit 1; }

echo ""
echo "=== distribution of MLST field formats (top 10) ==="
awk -F'\t' 'NR>1{gsub(/"/,"",$4); print ($4==""?"(empty)":$4)}' "$OUT/bvbrc_${TAG}_all.tsv" | sort | uniq -c | sort -rn | head -10

echo ""
echo "=== exact ST23 selection ==="
awk -F'\t' 'BEGIN{OFS="\t"} NR==1{print; next} {m=$4; gsub(/"/,"",m); if(m=="MLST.klebsiella.23") print}' \
    "$OUT/bvbrc_${TAG}_all.tsv" > "$OUT/bvbrc_${TAG}_ST23.tsv"
M=$(( $(wc -l < "$OUT/bvbrc_${TAG}_ST23.tsv") - 1 ))
echo "ST23 genomes: $M"
[ "$M" -lt 1 ] && exit 0

echo ""
echo "=== ST23 assembly quality ==="
printf '%-18s %s\n' "genome_status:" "$(awk -F'\t' 'NR>1{gsub(/"/,"",$9);print $9}' "$OUT/bvbrc_${TAG}_ST23.tsv" | sort | uniq -c | sort -rn | tr '\n' ' ')"
printf '%-18s %s\n' "genome_quality:" "$(awk -F'\t' 'NR>1{gsub(/"/,"",$10);print $10}' "$OUT/bvbrc_${TAG}_ST23.tsv" | sort | uniq -c | sort -rn | tr '\n' ' ')"
echo ""
echo "contig count quantiles / N50 / completeness / contamination:"
python3 - "$OUT/bvbrc_${TAG}_ST23.tsv" <<'PY'
import sys,csv,statistics as st
rows=list(csv.DictReader(open(sys.argv[1]),delimiter='\t'))
def col(k):
    v=[]
    for r in rows:
        x=(r.get(k) or '').strip('"')
        try: v.append(float(x))
        except: pass
    return sorted(v)
for k,unit in (('contigs',''),('contig_n50','bp'),('checkm_completeness','%'),('checkm_contamination','%')):
    v=col(k)
    if v: print(f"  {k:22} n={len(v):4}  median {st.median(v):>10,.0f} {unit}   range {v[0]:,.0f}-{v[-1]:,.0f}")
    else: print(f"  {k:22} no data")
yr=[ (r.get('collection_year') or '').strip('"') for r in rows]
yr=[y for y in yr if y.isdigit()]
if yr: print(f"  collection year        n={len(yr)}  {min(yr)}-{max(yr)}")
print(f"  with assembly_accession: {sum(1 for r in rows if (r.get('assembly_accession') or '').strip('\"'))}/{len(rows)}")
PY
echo ""
echo "output: $OUT/bvbrc_${TAG}_ST23.tsv"
