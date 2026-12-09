#!/usr/bin/env bash
# ============================================================
# 04_recombination.sh - recombination-filtered SNP analysis of the ST23 clonal group
#   snippy (reads vs reference) -> snippy-core -> Gubbins -> pairwise SNP distances
# Usage: cd <project root> && bash scripts/04_recombination.sh <sequencing data directory>
#   e.g. bash scripts/04_recombination.sh /path/to/reads
# Environment: conda env "recomb" (snippy, gubbins)
# ============================================================
set -eu

DATA_DIR="${1:?Usage: bash scripts/04_recombination.sh <sequencing data directory>}"
[ -d "$DATA_DIR" ] || { echo "Error: $DATA_DIR not found (is the external drive mounted?)"; exit 1; }

PROJ="$(pwd)"
OUT="$PROJ/05_recomb"
LOGS="$PROJ/logs"
REF="$OUT/NTUH-K2044.fasta"
mkdir -p "$OUT/snippy" "$LOGS"
CPUS=6

# Analysis set: the 13 isolates of the ST23 clonal group
STRAINS="A11 A1159 A1168 A17 A33 A35 A48 A5 A54 A9 A927 A933 A957"

# conda activation scripts reference unset variables; disable set -u around them
set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate recomb
set -u

# ---------- A) reference genome NTUH-K2044 (reference ST23-K1 strain) ----------
if [ ! -s "$REF" ]; then
    echo "=== [1/4] downloading reference genome NTUH-K2044 (AP006725) ==="
    curl -fsSL -o "$REF" \
      "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=AP006725&rettype=fasta&retmode=text" \
      || { echo "Download failed, please retry"; exit 1; }
    echo "    size $(du -h "$REF" | cut -f1), sequences $(grep -c '^>' "$REF")"
else
    echo "=== [1/4] reference genome already present ==="
fi

# ---------- B) snippy, one isolate at a time ----------
echo ""
N=$(echo $STRAINS | wc -w | tr -d ' ')
echo "=== [2/4] snippy variant calling ($N isolates, about 5 min each) ==="
i=0
for S in $STRAINS; do
    i=$((i+1))
    if [ -s "$OUT/snippy/$S/snps.aligned.fa" ]; then echo "    [$i/$N] $S already done"; continue; fi
    R1=$(find "$DATA_DIR" -name "${S}.HQ_R1.fq.gz" ! -name "._*" 2>/dev/null | head -1)
    R2="${R1/HQ_R1/HQ_R2}"
    if [ -z "$R1" ] || [ ! -s "$R2" ]; then
        echo "    [$i/$N] $S !! reads not found, skipping"; echo "$S" >> "$LOGS/failed_snippy.txt"; continue
    fi
    printf "    [%d/%d] %-7s %s ... " "$i" "$N" "$S" "$(date '+%H:%M')"
    START=$(date +%s)
    if snippy --outdir "$OUT/snippy/$S" --ref "$REF" \
              --R1 "$R1" --R2 "$R2" --cpus "$CPUS" --force \
              >> "$LOGS/snippy.log" 2>&1; then
        echo "done ($(( ($(date +%s)-START)/60 )) min)"
    else
        echo "failed"; echo "$S" >> "$LOGS/failed_snippy.txt"
    fi
done

# ---------- C) core alignment ----------
echo ""
echo "=== [3/4] building core alignment ==="
cd "$OUT"
snippy-core --ref "$REF" --prefix core snippy/*/ > "$LOGS/snippy-core.log" 2>&1
snippy-clean_full_aln core.full.aln > core.clean.full.aln
echo "    alignment length $(python3 -c "
n=None;L=0
for ln in open('core.clean.full.aln'):
    if ln.startswith('>'):
        n=(n or 0)+1
        if n==2: break
    elif n==1: L+=len(ln.strip())
print(format(L,','))") bp, sequences $(grep -c '^>' core.clean.full.aln)"

# ---------- D) Gubbins ----------
echo ""
echo "=== [4/4] Gubbins recombination removal (about 10-20 min) ==="
run_gubbins.py --prefix gubbins --threads "$CPUS" core.clean.full.aln \
    > "$LOGS/gubbins.log" 2>&1 \
  || { echo "Gubbins failed, see $LOGS/gubbins.log"; exit 1; }

snp-sites -c -o gubbins.snps.aln gubbins.filtered_polymorphic_sites.fasta 2>/dev/null \
  || cp gubbins.filtered_polymorphic_sites.fasta gubbins.snps.aln

# ---------- E) pairwise SNP distances ----------
echo ""
echo "=== recombination-filtered pairwise SNP distances ==="
python3 - "$OUT/gubbins.snps.aln" "$OUT/snp_distances_nonrecomb.tsv" <<'PYEOF'
import sys, itertools, statistics
aln, out = sys.argv[1], sys.argv[2]
seqs={}; name=None; buf=[]
for line in open(aln):
    line=line.rstrip()
    if line.startswith('>'):
        if name: seqs[name]=''.join(buf)
        name=line[1:].split()[0]; buf=[]
    else: buf.append(line)
if name: seqs[name]=''.join(buf)
for k in list(seqs):
    if k.lower().startswith('ref'): seqs.pop(k)
names=sorted(seqs)
d={}
for a,b in itertools.combinations(names,2):
    n=sum(1 for x,y in zip(seqs[a],seqs[b]) if x!=y and x in 'ACGTacgt' and y in 'ACGTacgt')
    d[(a,b)]=d[(b,a)]=n
with open(out,'w') as f:
    f.write('\t'+'\t'.join(names)+'\n')
    for a in names:
        f.write(a+'\t'+'\t'.join(str(d.get((a,b),0)) for b in names)+'\n')
pw=sorted(d[(a,b)] for a,b in itertools.combinations(names,2))
print(f"  isolates {len(names)}, pairs {len(pw)}")
print(f"  median {statistics.median(pw):.0f} SNPs, range {pw[0]}-{pw[-1]}")
for thr in (10,25,50):
    c=[(a,b,d[(a,b)]) for a,b in itertools.combinations(names,2) if d[(a,b)]<=thr]
    print(f"  <={thr} SNPs: {len(c)} pairs")
    if thr==25:
        for a,b,v in sorted(c,key=lambda x:x[2]): print(f"      {a} - {b}: {v}")
PYEOF

echo ""
echo "=== done ==="
echo "recombination-filtered SNP distances : $OUT/snp_distances_nonrecomb.tsv"
echo "predicted recombination blocks       : $OUT/gubbins.recombination_predictions.gff"
echo "recombination-filtered tree          : $OUT/gubbins.final_tree.tre"
