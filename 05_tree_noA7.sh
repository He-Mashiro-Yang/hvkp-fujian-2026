#!/usr/bin/env bash
# ============================================================
# 05_tree_noA7.sh - rebuild the 37-isolate core-genome tree with A7 (K. quasipneumoniae) removed
# Usage: cd <project root> && bash scripts/05_tree_noA7.sh
# Environment: conda env "phylo"
# Note: no existing file is overwritten; results are written to 04_tree_37/
# ============================================================
set -e

PROJ="$(pwd)"
SRC="$PROJ/04_tree/panaroo/core_gene_alignment.aln"
OUT="$PROJ/04_tree_37"
LOGS="$PROJ/logs"
mkdir -p "$OUT" "$LOGS"
CPUS=6
DROP="A7"

[ -s "$SRC" ] || { echo "Error: $SRC not found"; exit 1; }

set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate phylo
set -u

if command -v iqtree2 >/dev/null 2>&1; then IQ=iqtree2
elif command -v iqtree >/dev/null 2>&1; then IQ=iqtree
else echo "Error: iqtree not found"; exit 1; fi

# ---------- A) drop the named isolate from the core-gene alignment ----------
echo "=== [1/3] dropping $DROP ==="
python3 - "$SRC" "$OUT/core_gene_alignment_37.aln" "$DROP" <<'PYEOF'
import sys
src,dst,drop = sys.argv[1], sys.argv[2], set(sys.argv[3].split(','))
kept=0; skipped=0; name=None; buf=[]
out=open(dst,'w')
def flush():
    global kept,skipped
    if name is None: return
    if name.split()[0] in drop: skipped+=1; return
    out.write('>'+name+'\n'+''.join(buf)+'\n'); kept+=1
for line in open(src):
    line=line.rstrip()
    if line.startswith('>'):
        flush(); name=line[1:]; buf=[]
    else: buf.append(line)
flush(); out.close()
print(f'    kept {kept}, dropped {skipped}')
PYEOF

# ---------- B) re-extract SNPs and constant sites ----------
echo ""
echo "=== [2/3] re-extracting SNPs (some sites become constant after removal) ==="
snp-sites -c -o "$OUT/core_snps_37.aln" "$OUT/core_gene_alignment_37.aln"
CONST=$(snp-sites -C "$OUT/core_gene_alignment_37.aln")
echo "$CONST" > "$OUT/constant_sites_37.txt"
echo "    constant sites (A,C,G,T): $CONST"
python3 -c "
n=0;L=0
for line in open('$OUT/core_snps_37.aln'):
    if line.startswith('>'): n+=1
    elif n==1: L+=len(line.strip())
print(f'    isolates {n}, SNP sites {L}')
"

# ---------- C) tree inference ----------
echo ""
echo "=== [3/3] IQ-TREE inference (about 15 min) ==="
"$IQ" -s "$OUT/core_snps_37.aln" -m GTR+F+I+G4 -fconst "$CONST" \
      -B 1000 -alrt 1000 -T "$CPUS" --prefix "$OUT/crkp37" \
      > "$LOGS/iqtree37.log" 2>&1

echo ""
echo "=== done ==="
echo "tree file: $OUT/crkp37.treefile"
python3 -c "
import re
t=open('$OUT/crkp37.treefile').read()
bl=sorted(float(x) for x in re.findall(r':([0-9.eE-]+)',t))
print(f'  branch-length range {bl[0]:.8f} - {bl[-1]:.6f} (longest/shortest {bl[-1]/max(bl[0],1e-9):.0f})')
"
