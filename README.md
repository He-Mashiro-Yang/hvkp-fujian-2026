# Analysis scripts

Scripts used for the genomic analysis of 38 clinical *Klebsiella pneumoniae* complex isolates
described in the accompanying manuscript. Every figure and table in the paper is produced by one of
the `make_*.py` scripts from the intermediate files written by the numbered pipeline scripts.

All scripts are run from the **project root**, not from this directory:

```bash
cd <project root>
bash scripts/04_recombination.sh /path/to/reads
python3 scripts/make_fig1.py
```

## Software

| Tool | Version used | Where it is needed |
|---|---|---|
| Shovill | 1.1.0, with the SKESA 2.5.1 assembler | assembly (run outside these scripts) |
| Bakta | 1.12.2 | annotation (run outside these scripts) |
| Kleborate | **3.3.0b1** | `06h`, `06j`, `08c`, `09b` |
| Kaptive | bundled with Kleborate | as above |
| snippy / snippy-core | 4.6.0 | `04`, `07` |
| Gubbins | 3.4 | `04`, `07` |
| IQ-TREE | 3.1.4 | `05` |
| Parsnp | 1.5.3 | `06d` |
| Mash | 2.3 | `06f`, `06i` |
| Panaroo | 1.8.1 | pan-genome (run outside these scripts) |
| Python | >= 3.10, with numpy, pandas, scipy, matplotlib, biopython | all `make_*.py`, `08b`, `09a`, `09c` |

The Kleborate version matters: `09b` refuses to run unless `kleborate --version` reports 3.3.0b1,
because the public comparison genomes and the study isolates must be typed with the same version for
their genotypes to be comparable.

Conda environments used by the authors, referenced by name inside the shell scripts:
`recomb` (snippy, gubbins), `phylo` (iqtree, mash), `parsnp`, `kleb` (Kleborate).
Override the Kleborate environment with `KLEB_ENV=<name>`.

## Order

**Assembly, annotation and typing** were run outside this repository; their outputs are assumed to be
in `01_quast/`, `02_typing/` and `03_annotation/`.

| Step | Script | Produces |
|---|---|---|
| 1 | `04_recombination.sh <reads dir>` | recombination-filtered SNP distances for the ST23 group |
| 2 | `05_tree_noA7.sh` | 37-isolate core-genome tree with *K. quasipneumoniae* removed |
| 3 | `06a_fetch_metadata.sh [China\|all]` | BV-BRC metadata |
| 4 | `06b_select.sh [china\|global]` | quality-filtered ST23 selection |
| 5 | `06b2_global_subsample.py` | stratified global ST23 subsample |
| 6 | `06c_download.sh [china\|global]` | public genome downloads (resumable) |
| 7 | `06d_parsnp.sh [china\|global]` | national / global ST23 context trees |
| 8 | `06f_mash_global.sh` → `06i_qc_st23.sh` → `06j_verify_suspects.sh` | Mash screen and verification of public ST23 labels |
| 9 | `06g_fetch_st.sh <ST>` → `06h_st1265_compare.sh` | ST1265 comparison genomes |
| 10 | `07_recomb_cc23.sh` | CC23 recombination analysis (ST1265 replacement) |
| 11 | `08a_fetch_st_panel.sh` → `08b_scan_donor.py` → `08c_verify_donor.sh` | donor search for the replaced segment |
| 12 | `09a_select_lineage_panel.py` → `09b_fetch_and_type_panel.sh` → `09c_hvkpp_by_lineage.py` | national virulence-carriage panel |

| 13 | `47_slv_scan_v5.py` | excess-divergence tract caller: window SNP densities against the highest density any control genome reaches in the same window, merged across short gaps but never across a contig boundary |
| 14 | `48_negative_control.py` | the same rule on pairs differing at two or more MLST loci |
| 15 | `50_fetch_global_meta.sh` -> `51_verify_mlst_labels.py` -> `52_global_pairs.py` | BV-BRC metadata, independent check of its two MLST label forms, and selection of the single-locus-variant pairs to test |
| 16 | `54_stream_align.py` or `55_stream_parallel.py` | fetch, align and discard one genome at a time, keeping only window profiles (the parallel version is the same job on several workers) |
| 17 | `56_global_scan.py` | aggregates the cached profiles into the 239-pair survey |
| 18 | `57_inhouse_slv.py` | the same rule on this study's own ST23 isolates and their three single-locus variants |
| 19 | `59_verify_novel_alleles.py` -> `61_check_a49_indel.py` | read-level support for the four inexact MLST allele calls, and the indel check for A49 |
| 20 | `63_national_convergence.py` | the panel and re-weighted national estimate of convergence (an aerobactin locus with three or more acquired resistance genes) |
| 21 | `62_mdh_frameshift.py` | the consequence of the A49 *mdh* deletion in the coordinates of the gene: frameshift codon, premature stop and protein length, against an intact *mdh* from an ST23 control |

## Environment variables

Several scripts read their inputs from environment variables rather than hard-coded paths:

| Variable | Used by | Meaning |
|---|---|---|
| `ROOT` | all numbered scripts from 47 on | project root (default: `$HOME/CRKP`) |
| `MINIMAP2` | 47, 54, 55, 56, 57, 59, 61 | path to the minimap2 binary if it is not on `PATH` |
| `READS` | 59, 61 | directory holding the per-isolate read files (default: `$ROOT/reads`) |
| `TABLE_S1` | 57 | path to Supplementary Table S1, which supplies the isolate-to-ST mapping (default: `$ROOT/TableS1.tsv`) |
| `WORKERS`, `STAGGER` | 55 | worker count and the delay between download starts |

Example:

```bash
MINIMAP2=/path/to/minimap2 ROOT=$PWD READS=/path/to/reads \
  python3 scripts/59_verify_novel_alleles.py
```

`figure_s12_slv_survey.py` draws Supplementary Figure S12 from `50_global/global_scan_v5.tsv` and
takes that file's path as its one optional argument.

`make_fig1.py` … `make_fig8.py`, `make_figS10.py`, `make_fig_clinical.py`,
`make_fig_st1265_recomb.py`, `make_biofilm.py`, `make_tables.py`, `make_itol*.py` are run last, in
any order, once the steps they depend on have completed. `treeutil.py` is a shared module (Newick
parsing and midpoint rooting, standard library only) and is not run directly.

## Directory names

The authors' working tree used several non-ASCII file and directory names. They were renamed for this
release; rename them the same way, or adjust the constants at the top of the affected scripts.

| In this repository | In the authors' working tree |
|---|---|
| `submission_package/` | the manuscript package directory |
| `02_typing/plasmidfinder_matrix.tsv` | PlasmidFinder presence/absence matrix |
| `02_typing/resfinder_matrix.tsv` | ResFinder presence/absence matrix |
| `02_typing/vfdb_matrix.tsv` | VFDB presence/absence matrix |
| `02_typing/amrfinder_merged.tsv` | merged AMRFinderPlus output |
| `01_quast/quast_qc_summary.tsv` | QUAST QC summary |

`01_quast/quast_qc_summary.tsv` is read by `make_tables.py` and must have the column headers
`sample`, `contigs`, `size_Mb`, `N50kb`, `GC%`, `verdict`.

## Inputs not included here

Sequencing reads and genome assemblies are not part of this repository; see the Data availability
statement in the manuscript. `make_biofilm.py` needs the quality-filtered FASTQ files for isolates
A53 and A11: set `READS_DIR` to the directory containing them, or `READS_A53` and `READS_A11` to the
files directly.

Public comparison genomes are downloaded by `06c_download.sh` and `09b_fetch_and_type_panel.sh` from
the BV-BRC Data API; every genome used is listed with its accession in Supplementary Table S22.
