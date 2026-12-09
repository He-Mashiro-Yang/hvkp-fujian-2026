#!/usr/bin/env bash
# 08c - independently verify the ST and species of the candidate donor genomes
set -eu
PROJ="$(pwd)"; DIR="$PROJ/16_donor"; mkdir -p "$DIR/genomes"
for g in 573.41281 573.32106 573.78866; do
    [ -s "$PROJ/15_panel/genomes/$g.fna" ] && cp -f "$PROJ/15_panel/genomes/$g.fna" "$DIR/genomes/$g.fasta"
done
cp -f "$PROJ/genomes/A53.fasta" "$DIR/genomes/LOCAL_A53.fasta"
echo "verifying $(ls "$DIR/genomes"/*.fasta | wc -l | tr -d ' ') genomes"
set +u; source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate kleb; set -u
kleborate -a "$DIR/genomes"/*.fasta -o "$DIR/kleborate" \
  -m general__contig_stats,general__species,kpsc__mlst,kpsc__kaptive,kpsc__virulence_score \
  > "$PROJ/logs/kleborate_donor.log" 2>&1 || { echo "failed"; tail -20 "$PROJ/logs/kleborate_donor.log"; exit 1; }
python3 - "$DIR" <<'PY'
import csv,sys,glob,os
f=sorted(glob.glob(os.path.join(sys.argv[1],'kleborate','*_output.txt')))[0]
rows=list(csv.DictReader(open(f),delimiter='\t'))
print(f"\n{'genome':20}{'species':26}{'ST':12}{'K_locus':10}{'vir'}")
for r in rows:
    print(f"{r['strain']:20}{r.get('general__species__species','-'):26}"
          f"{r.get('kpsc__mlst__ST','-'):12}{r.get('kpsc__kaptive__K_locus','-'):10}"
          f"{r.get('kpsc__virulence_score__virulence_score','-')}")
PY
