#!/usr/bin/env bash
# ============================================================
# 07_recomb_cc23.sh - CC23 recombination analysis (13 ST23 + A53 + 4 public ST1265)
#   snippy --ctgs (assemblies) throughout for method consistency -> snippy-core -> Gubbins
# Usage: cd <project root> && bash scripts/07_recomb_cc23.sh
# Environment: conda env "recomb"
# Note: 05_recomb is left untouched; output goes to 13_recomb_cc23
# ============================================================
set -eu
PROJ="$(pwd)"
OUT="$PROJ/13_recomb_cc23"
LOGS="$PROJ/logs"
REF="$PROJ/05_recomb/NTUH-K2044.fasta"
CPUS=6
mkdir -p "$OUT/snippy" "$LOGS"
[ -s "$REF" ] || { echo "Error: reference $REF not found"; exit 1; }

set +u; source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate recomb; set -u
command -v snippy >/dev/null || { echo "!! snippy not present in the recomb environment"; exit 1; }

LOCAL="A11 A1159 A1168 A17 A33 A35 A48 A5 A54 A9 A927 A933 A957 A53"
PUB="573.28585 573.39654 573.49605 573.52633"
N=$(( $(echo $LOCAL | wc -w) + $(echo $PUB | wc -w) ))

echo "=== [1/3] snippy --ctgs ($N genomes, about 1-2 min each) ==="
i=0
for S in $LOCAL; do
    i=$((i+1))
    if [ -s "$OUT/snippy/$S/snps.aligned.fa" ]; then echo "    [$i/$N] $S already done"; continue; fi
    FA="$PROJ/genomes/$S.fasta"
    [ -s "$FA" ] || { echo "    [$i/$N] $S !! $FA not found"; continue; }
    printf "    [%d/%d] %-10s %s ... " "$i" "$N" "$S" "$(date '+%H:%M')"
    if snippy --outdir "$OUT/snippy/$S" --ref "$REF" --ctgs "$FA" --cpus "$CPUS" --force \
         >> "$LOGS/snippy_cc23.log" 2>&1; then echo "ok"; else echo "failed"; fi
done
for G in $PUB; do
    i=$((i+1))
    S="ST1265_$G"
    if [ -s "$OUT/snippy/$S/snps.aligned.fa" ]; then echo "    [$i/$N] $S already done"; continue; fi
    FA="$PROJ/12_st1265/genomes/$G.fasta"
    [ -s "$FA" ] || { echo "    [$i/$N] $S !! $FA not found"; continue; }
    printf "    [%d/%d] %-10s %s ... " "$i" "$N" "$S" "$(date '+%H:%M')"
    if snippy --outdir "$OUT/snippy/$S" --ref "$REF" --ctgs "$FA" --cpus "$CPUS" --force \
         >> "$LOGS/snippy_cc23.log" 2>&1; then echo "ok"; else echo "failed"; fi
done

echo ""
echo "=== [2/3] core alignment ==="
cd "$OUT"
snippy-core --ref "$REF" --prefix core snippy/*/ > "$LOGS/snippy-core_cc23.log" 2>&1
snippy-clean_full_aln core.full.aln > core.clean.full.aln
echo "    alignment length $(python3 -c "
n=None;L=0
for ln in open('core.clean.full.aln'):
    if ln.startswith('>'):
        n=(n or 0)+1
        if n==2: break
    elif n==1: L+=len(ln.strip())
print(format(L,','))") bp, sequences $(grep -c '^>' core.clean.full.aln)"

echo ""
echo "=== [3/3] Gubbins (about 15-40 min) ==="
run_gubbins.py --prefix gubbins --threads "$CPUS" core.clean.full.aln \
    > "$LOGS/gubbins_cc23.log" 2>&1 \
  || { echo "Gubbins failed, see $LOGS/gubbins_cc23.log"; tail -20 "$LOGS/gubbins_cc23.log"; exit 1; }

echo ""
echo "=== done ==="
echo "recombination predictions : $OUT/gubbins.recombination_predictions.gff"
echo "per-branch statistics     : $OUT/gubbins.per_branch_statistics.csv"
echo "node-labelled tree        : $OUT/gubbins.node_labelled.final_tree.tre"
echo "number of blocks          : $(grep -vc '^#' "$OUT/gubbins.recombination_predictions.gff" 2>/dev/null || echo '?')"
