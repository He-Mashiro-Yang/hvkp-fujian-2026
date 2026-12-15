#!/usr/bin/env python3
"""62 - consequence of the 10-bp mdh deletion in A49, in the coordinates of the gene.

Script 59 verified the deletion against the reads. This script asks what it does to
the protein, using an intact mdh from an ST23 control as the reference frame rather
than the extracted locus piece, so that codon numbers are the gene's own.

Steps:
  1. take the intact mdh CDS of the control from its Bakta annotation;
  2. locate the homologous region in the A49 assembly by its flanking 40-mers;
  3. compare the two nucleotide sequences to locate the deletion;
  4. translate both and report the frameshift codon, the premature stop and the
     resulting protein length;
  5. report, across all annotated isolates, how many carry a full-length
     malate dehydrogenase call.

Run from the project root:  cd ~/CRKP && python3 scripts/62_mdh_frameshift.py
Inputs : genomes/*.fasta, 03_annotation/<isolate>/<isolate>.tsv
Outputs: stdout only.
"""
import csv, pathlib, sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
CONTROL, TEST, PRODUCT = 'A11', 'A49', 'Malate dehydrogenase'
BASES = 'TCAG'
AMINO = ('FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG')
CODON = {a + b + c: AMINO[i]
         for i, (a, b, c) in enumerate((x, y, z) for x in BASES for y in BASES for z in BASES)}


def translate(dna):
    return ''.join(CODON.get(dna[i:i + 3].upper(), 'X') for i in range(0, len(dna) // 3 * 3, 3))


def revcomp(s):
    return s.translate(str.maketrans('ACGTacgt', 'TGCAtgca'))[::-1]


def read_fasta(path):
    out, key = {}, None
    for line in open(path):
        line = line.rstrip()
        if line.startswith('>'):
            key = line[1:].split()[0]
            out[key] = []
        elif key:
            out[key].append(line)
    return {k: ''.join(v) for k, v in out.items()}


def cds_from_bakta(isolate, product):
    """Return (contig, start, end, strand) of the single CDS with this product."""
    path = ROOT / '03_annotation' / isolate / f'{isolate}.tsv'
    hits = [r for r in csv.reader(open(path), delimiter='\t')
            if len(r) > 7 and r[1] == 'cds' and r[7] == product]
    if len(hits) != 1:
        sys.exit(f'{isolate}: expected one "{product}" CDS, found {len(hits)}')
    r = hits[0]
    return r[0], int(r[2]), int(r[3]), r[4]


def locate(region, assembly):
    """Find the region in the assembly by its terminal 40-mers; return the slice."""
    for contig, seq in assembly.items():
        for strand, s in (('+', seq), ('-', revcomp(seq))):
            i, j = s.find(region[:40]), s.find(region[-40:])
            if i >= 0 and j >= 0:
                return contig, strand, s[i:j + 40]
    sys.exit('homologous region not found')


ctg, start, end, strand = cds_from_bakta(CONTROL, PRODUCT)
asm_c = read_fasta(ROOT / 'genomes' / f'{CONTROL}.fasta')
key = next(k for k in asm_c if k.endswith(ctg.replace('contig_', 'contig')))
ref = asm_c[key][start - 1:end]
if strand == '-':
    ref = revcomp(ref)
print(f'{CONTROL} {PRODUCT}: {ctg}:{start}-{end}({strand})  {len(ref)} bp')

prot_ref = translate(ref).rstrip('*')
print(f'  intact protein: {len(prot_ref)} aa, internal stops: {prot_ref.count("*")}')

contig, sense, test = locate(ref, read_fasta(ROOT / 'genomes' / f'{TEST}.fasta'))
print(f'{TEST} homologous region: {contig}({sense})  {len(test)} bp  '
      f'({len(test) - len(ref):+d} bp)')

k = 0
while k < min(len(ref), len(test)) and ref[k] == test[k]:
    k += 1
prot_test = translate(test)
stop = prot_test.find('*')
print(f'  first difference at nucleotide {k + 1} -> codon {k // 3 + 1}')
print(f'  premature stop at codon {stop + 1}, {stop + 1 - (k // 3 + 1)} codons downstream')
print(f'  truncated protein: {stop} aa (reference {len(prot_ref)} aa)')
for motif in ('IGIITNPVNTT', 'GGHSGVTILPLL'):
    print(f'  motif {motif}: reference residue {prot_ref.find(motif) + 1}, '
          f'retained in {TEST}: {motif in prot_test[:stop]}')

annotated = sorted(d.name for d in (ROOT / '03_annotation').iterdir() if d.is_dir())
without = [s for s in annotated
           if not any(len(r) > 7 and r[1] == 'cds' and r[7] == PRODUCT
                      for r in csv.reader(open(ROOT / '03_annotation' / s / f'{s}.tsv'),
                                          delimiter='\t'))]
print(f'\nisolates annotated: {len(annotated)}; without a "{PRODUCT}" CDS: {without or "none"}')
