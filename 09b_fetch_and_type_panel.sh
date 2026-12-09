#!/usr/bin/env bash
# ============================================================
# 09b_fetch_and_type_panel.sh - download the lineage panel and type it with Kleborate
#   download mechanism identical to 06c_download.sh (BV-BRC Data API, resumable)
#   conda environment as in 06h/06j/08c (default: kleb; override with KLEB_ENV)
#   Kleborate must match the version used for the study isolates: v3.3.0b1
# Usage: cd <project root> && bash scripts/09b_fetch_and_type_panel.sh
#        other environment: KLEB_ENV=<name> bash scripts/09b_fetch_and_type_panel.sh
# Interruptible; re-running resumes where it stopped
# ============================================================
set -u
PROJ="$(pwd)"
OUT="$PROJ/09_public"; DIR="$OUT/genomes_panel"
IDS="$OUT/lineage_panel_ids.txt"
FAIL="$OUT/failed_panel.txt"
KLEB_OUT="$PROJ/30_lineage_panel/kleborate"
LOGS="$PROJ/logs"; LOG="$LOGS/kleborate_panel.log"
THREADS="${THREADS:-4}"
# the same module set as 06h_st1265_compare.sh; the -p kpsc preset includes kpsc__cgmlst,
# which needs a separately downloaded MiST database and is not used here.
MODULES="${MODULES:-general__contig_stats,general__species,kpsc__mlst,kpsc__kaptive,kpsc__virulence_score,kpsc__resistance_score,kpsc__resistance_gene_count,kpsc__amr,klebsiella__abst,klebsiella__ybst,klebsiella__smst,klebsiella__rmst,klebsiella__rmpa2,klebsiella__peg-344}"
KLEB_ENV="${KLEB_ENV:-kleb}"
mkdir -p "$DIR" "$KLEB_OUT" "$LOGS"
[ -s "$IDS" ] || { echo "Error: $IDS not found - run python3 scripts/09a_select_lineage_panel.py first"; exit 1; }

# ---------- activate the conda environment (as in 06h/06j/08c) ----------
set +u
source "$(conda info --base 2>/dev/null)/etc/profile.d/conda.sh" 2>/dev/null \
  || { echo "!! conda not found; run conda init, or activate an environment containing Kleborate and re-run"; exit 1; }
conda activate "$KLEB_ENV" 2>/dev/null || {
    echo "!! cannot activate conda environment '$KLEB_ENV'. Available environments:"; conda env list;
    echo "   specify one with KLEB_ENV=<name> bash scripts/09b_fetch_and_type_panel.sh"; exit 1; }
set -u
command -v kleborate >/dev/null || { echo "!! kleborate not present in environment '$KLEB_ENV'"; exit 1; }

# ---------- version check ----------
VER=$(kleborate --version 2>&1 | head -1)
echo "conda environment: $KLEB_ENV"
echo "Kleborate : $VER"
case "$VER" in
  *3.3.0b1*) : ;;
  *) echo "!! version differs from the one used in this study (3.3.0b1); public and study genotypes would not be directly comparable."
     echo "   To proceed anyway, comment out this check and state both versions in the Methods."; exit 1 ;;
esac

# ---------- download ----------
: > "$FAIL"
N=$(wc -l < "$IDS" | tr -d ' '); i=0; ok=0; skip=0; fail=0; START=$(date +%s)
echo ""
echo "=== [1/2] downloading $N genomes -> $DIR ==="
while read -r gid; do
    gid=$(printf '%s' "$gid" | tr -d '[:space:]'); [ -z "$gid" ] && continue
    i=$((i+1)); f="$DIR/${gid}.fna"
    if [ -s "$f" ] && [ "$(wc -c < "$f" | tr -d ' ')" -gt 1000000 ] && [ "$(head -c 1 "$f")" = ">" ]; then
        skip=$((skip+1)); ok=$((ok+1))
    else
        url="https://www.bv-brc.org/api/genome_sequence/?eq(genome_id,${gid})&http_accept=application/dna+fasta&limit(10000)"
        if curl -fsSL --max-time 180 "$url" -o "$f" 2>/dev/null \
           && [ -s "$f" ] && [ "$(head -c 1 "$f")" = ">" ] \
           && [ "$(wc -c < "$f" | tr -d ' ')" -gt 1000000 ]; then ok=$((ok+1))
        else rm -f "$f" 2>/dev/null; fail=$((fail+1)); echo "$gid" >> "$FAIL"; fi
        sleep 0.2
    fi
    if [ $((i % 10)) -eq 0 ]; then
        el=$(( $(date +%s) - START )); eta=$(( i>0 ? el*(N-i)/i/60 : 0 ))
        printf '  %4d/%d  ok %d  failed %d   elapsed %d min  eta %d min\n' "$i" "$N" "$ok" "$fail" "$((el/60))" "$eta"
    fi
done < "$IDS"
echo "download complete: ok ${ok} (skipped ${skip} already present), failed ${fail}"
[ "$fail" -gt 0 ] && echo "failure list: ${FAIL} (re-run this script to resume)"

# ---------- Kleborate ----------
NF=$(ls "$DIR"/*.fna 2>/dev/null | wc -l | tr -d ' ')
[ "$NF" -gt 0 ] || { echo "!! no genome available to type"; exit 1; }
echo ""
echo "=== [2/2] Kleborate typing of $NF genomes (${THREADS} threads, expect several hours) ==="
echo "log: $LOG"
kleborate -a "$DIR"/*.fna -o "$KLEB_OUT" -m "$MODULES" -t "$THREADS" > "$LOG" 2>&1 || {
    echo "!! Kleborate failed; tail of the log:"; tail -25 "$LOG"
    echo ""; echo "available modules:"; kleborate --list_modules 2>&1 | head -30; exit 1; }

echo ""
echo "output directory: $KLEB_OUT"
ls -la "$KLEB_OUT"
echo "next: python3 scripts/09c_hvkpp_by_lineage.py"
