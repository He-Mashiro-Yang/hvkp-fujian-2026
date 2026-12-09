#!/usr/bin/env bash
# ============================================================
# 06d_parsnp.sh - core-genome tree of the study ST23 isolates plus public ST23 genomes
# Usage: cd <project root> && bash scripts/06d_parsnp.sh [china|global]
# Environment: conda env "parsnp"
# ============================================================
set -e
TAG="${1:-china}"
PROJ="$(pwd)"
PUB="$PROJ/09_public/genomes_${TAG}"
WORK="$PROJ/10_context_${TAG}"
REF="$PROJ/05_recomb/NTUH-K2044.fasta"
LOGS="$PROJ/logs"
CPUS=6
mkdir -p "$WORK/input" "$LOGS"

[ -d "$PUB" ] || { echo "Error: ${PUB} not found; run 06c first"; exit 1; }
[ -s "$REF" ] || { echo "Error: reference genome $REF not found"; exit 1; }

# study isolates included: 13 ST23 plus A53 (ST1265-K1, a close relative, to see where it falls)
OURS="A11 A1159 A1168 A17 A33 A35 A48 A5 A54 A9 A927 A933 A957 A53"

echo "=== [1/3] preparing input directory ==="
rm -f "$WORK/input"/*.fna "$WORK/input"/*.fasta 2>/dev/null || true
n=0
for f in "$PUB"/*.fna; do [ -s "$f" ] && cp "$f" "$WORK/input/$(basename "$f")" && n=$((n+1)); done
echo "    public genomes: $n"
m=0
for s in $OURS; do
    if [ -s "$PROJ/genomes/$s.fasta" ]; then
        cp "$PROJ/genomes/$s.fasta" "$WORK/input/LOCAL_${s}.fna"; m=$((m+1))
    else echo "    !! missing $s"; fi
done
echo "    study genomes: ${m} (prefixed LOCAL_ so they can be spotted on the tree)"
echo "    total: $((n+m))"

set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate parsnp
set -u

echo ""
echo "=== [2/3] Parsnp core-genome alignment (about 1-2 h) ==="
rm -rf "$WORK/parsnp_out"
parsnp -r "$REF" -d "$WORK/input" -o "$WORK/parsnp_out" -p "$CPUS" -c \
    > "$LOGS/parsnp_${TAG}.log" 2>&1 || { echo "Parsnp failed, see $LOGS/parsnp_${TAG}.log"; tail -20 "$LOGS/parsnp_${TAG}.log"; exit 1; }

echo ""
echo "=== [3/3] exporting alignment and tree ==="
cd "$WORK/parsnp_out"
[ -s parsnp.ggr ] && harvesttools -i parsnp.ggr -M parsnp_core.aln 2>/dev/null || true
if [ -s parsnp_core.aln ]; then
    python3 -c "
n=0;L=0
for line in open('parsnp_core.aln'):
    if line.startswith('>'): n+=1
    elif n==1: L+=len(line.strip())
print(f'    core alignment: {n} genomes x {L:,} bp')
"
fi
echo ""
echo "=== done ==="
echo "tree file:      $WORK/parsnp_out/parsnp.tree"
echo "core alignment: $WORK/parsnp_out/parsnp_core.aln"
echo "study isolates are marked with the LOCAL_ prefix on the tree"
