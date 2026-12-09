#!/usr/bin/env python3
"""Generate the manuscript tables -> 08_tables/"""
import csv, re, os, sys, collections
sys.path.insert(0,os.path.dirname(__file__))
from treeutil import parse, midpoint_root, layout

P='.'; OUT=f'{P}/08_tables'; os.makedirs(OUT,exist_ok=True)
kl={r['strain']:r for r in csv.DictReader(open(f'{P}/02_typing/kleborate_key_columns.tsv'),delimiter='\t')}
S=lambda f: re.sub(r'\.fasta$','',f.split('/')[-1])
def load(fn):
    d=collections.defaultdict(dict)
    for r in csv.DictReader(open(f'{P}/02_typing/{fn}'),delimiter='\t'): d[S(r['#FILE'])][r['GENE']]=r
    return d
vf=load('vfdb.tsv'); pl=load('plasmidfinder.tsv'); rf=load('resfinder.tsv')
INTR=re.compile(r'^(OqxA|OqxB|fosA|blaSHV|blaOKP)')
qc={r['sample']:r for r in csv.DictReader(open(f'{P}/01_quast/quast_qc_summary.tsv'),delimiter='\t')}
ALL=sorted(kl)                       # 38 isolates (including A7)
def W(name,hdr,rows):
    with open(f'{OUT}/{name}','w',newline='') as f:
        w=csv.writer(f,delimiter='\t'); w.writerow(hdr); w.writerows(rows)
    print(f'  {name}  ({len(rows)} rows)')

# ================= Table 1 =================
loci=lambda s:(('+' if {'iucA','iucB','iucC','iucD'}<=set(vf[s]) else '-'),
               ('+' if {'iroB','iroC','iroD','iroN'}<=set(vf[s]) else '-'),
               ('+' if {'irp1','irp2'}<=set(vf[s]) else '-'),
               ('+' if {'clbA','clbB'}<=set(vf[s]) else '-'),
               ('+' if 'rmpA' in vf[s] else '-'),
               ('+' if kl[s]['rmpA2'] not in ('-','') else '-'),
               ('+' if kl[s]['peg344'].startswith('present') else '-'))
rows=[]
for s in ALL:
    a=loci(s); acq=sorted(g for g in rf[s] if not INTR.match(g))
    vp='+' if any('repB_KLEB_VIR' in g for g in pl[s]) else '-'
    hv='Yes' if (a[0]=='+' and a[1]=='+' and a[6]=='+' and a[4]=='+' and a[5]=='+') else 'No'
    sp='K. quasipneumoniae' if s=='A7' else 'K. pneumoniae'
    rows.append([s,sp,kl[s]['ST'],kl[s]['K_locus'],kl[s]['K_type'],
                 kl[s]['O_locus'],kl[s]['virulence_score'],kl[s]['resistance_score'],
                 *a,hv,kl[s]['iuc'],kl[s]['ybt'],vp,len(acq),'; '.join(acq) or '-','','','','',''])
W('Table1_isolate_characteristics.tsv',
  ['Isolate','Species','ST','K locus','K type','O locus','Virulence score','Resistance score',
   'iuc','iro','ybt','clb','rmpA','rmpA2','peg-344','hvKp-p*','iuc lineage','ybt lineage',
   'Virulence plasmid replicon','No. acquired ARGs','Acquired ARGs',
   'Specimen','Ward','Community/Hospital acquired','Underlying disease','Outcome'],rows)

# ================= Table 2 =================
CLS={'bla':'β-lactams','aac':'Aminoglycosides','aad':'Aminoglycosides','aph':'Aminoglycosides',
     'ant':'Aminoglycosides','arm':'Aminoglycosides (16S RMTase)','rmt':'Aminoglycosides (16S RMTase)',
     'qnr':'Quinolones','tet':'Tetracyclines','sul':'Sulphonamides','dfr':'Trimethoprim',
     'mph':'Macrolides','msr':'Macrolides','ere':'Macrolides','Flo':'Phenicols','Cml':'Phenicols',
     'cat':'Phenicols','ARR':'Rifampicin','fos':'Fosfomycin','Oqx':'Efflux (intrinsic)'}
def dcls(g):
    for k,v in CLS.items():
        if g.lower().startswith(k.lower()): return v
    return 'Other'
cnt=collections.Counter(); who=collections.defaultdict(list)
for s in ALL:
    for g in rf[s]:
        if INTR.match(g): continue
        gg=g.split('_')[0]; cnt[gg]+=1; who[gg].append(s)
rows=[[dcls(g),g,f'{n} ({n/len(ALL)*100:.1f})','; '.join(sorted(who[g]))]
      for g,n in sorted(cnt.items(),key=lambda x:(dcls(x[0]),-x[1],x[0]))]
W('Table2_acquired_resistance_genes.tsv',
  ['Antimicrobial class','Gene','No. of isolates (%)','Isolates'],rows)

# ================= Table 3 =================
rows=[]
def add(cat,item,n,extra=''):
    rows.append([cat,item,f'{n} ({n/len(ALL)*100:.1f})',extra])
for nm,fn in [('Aerobactin (iuc)',lambda s:{'iucA','iucB','iucC','iucD'}<=set(vf[s])),
              ('Salmochelin (iro)',lambda s:{'iroB','iroC','iroD','iroN'}<=set(vf[s])),
              ('Yersiniabactin (ybt)',lambda s:{'irp1','irp2'}<=set(vf[s])),
              ('Colibactin (clb)',lambda s:{'clbA','clbB'}<=set(vf[s])),
              ('rmpA',lambda s:'rmpA' in vf[s]),
              ('rmpA2',lambda s:kl[s]['rmpA2'] not in ('-','')),
              ('peg-344',lambda s:kl[s]['peg344'].startswith('present'))]:
    add('Virulence locus',nm,sum(1 for s in ALL if fn(s)))
for lin,n in collections.Counter(kl[s]['iuc'] for s in ALL if kl[s]['iuc']!='-').most_common():
    add('Aerobactin lineage',lin,n)
for lin,n in collections.Counter(re.sub(r' \(.*','',kl[s]['rmp']) for s in ALL if kl[s]['rmp']!='-').most_common():
    add('Virulence plasmid type',lin,n)
cntp=collections.Counter(g.split('_')[0] for s in ALL for g in pl[s])
for g,n in cntp.most_common():
    add('Plasmid replicon',g,n)
for v,n in sorted(collections.Counter(int(kl[s]['virulence_score']) for s in ALL).items()):
    add('Virulence score',str(v),n)
W('Table3_virulence_and_plasmid_summary.tsv',
  ['Category','Item','No. of isolates (%)','Note'],rows)

# ================= Table S1 =================
rows=[]
for s in ALL:
    q=qc.get(s,{})
    rows.append([s,kl[s]['ST'],q.get('contigs',''),q.get('size_Mb',''),q.get('N50kb',''),
                 q.get('GC%',''),q.get('verdict',''),
                 'Klebsiella quasipneumoniae subsp. similipneumoniae' if s=='A7' else 'Klebsiella pneumoniae'])
W('TableS1_assembly_statistics.tsv',
  ['Isolate','ST','No. of contigs','Genome size (Mb)','N50 (kb)','GC (%)','QC flag','Species (GTDB)'],rows)

# ================= Table S2 =================
src=f'{P}/05_recomb/snp_distances_nonrecomb.tsv'
if os.path.exists(src):
    r=list(csv.reader(open(src),delimiter='\t'))
    W('TableS2_ST23_SNP_distances.tsv',['Isolate']+r[0][1:],r[1:])

print('\ndone.')
