#!/usr/bin/env python3
"""Figure S12: how far the replacement around a differing MLST locus extends.

Panel a is the length of the tract spanning the differing locus across the
concordantly positive single-locus-variant pairs of the public survey, with the
ST1265 event marked. Panel b is the within-pair comparison that carries the
evidence: how often the differing locus fell inside a tract against how often
the six shared loci of the same pair did, under successively more conservative
subsets.

Reads 50_global/global_scan_v5.tsv, written by scripts/56_global_scan.py.
Writes FigureS12.png and FigureS12.pdf beside this script's output folder.

Usage:  python3 figure_s12_slv_survey.py [path/to/global_scan_v5.tsv]
"""
import csv
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
SRC = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / 'global_scan_v5.tsv'
OUT = HERE

FOCAL, MUTED, GREY_TXT = '#1f6fb4', '#b8bdc4', '#6b7076'
ST1265 = 754.0


def style(sizes=(9, 8, 7)):
    base, mid, small = sizes
    mpl.rcParams.update({
        'font.size': base, 'axes.labelsize': base, 'axes.titlesize': base,
        'legend.fontsize': mid, 'xtick.labelsize': small, 'ytick.labelsize': small,
        'axes.titleweight': 'normal', 'axes.titlelocation': 'left',
        'axes.spines.top': False, 'axes.spines.right': False,
        'xtick.direction': 'out', 'ytick.direction': 'out',
        'legend.frameon': False, 'savefig.dpi': 400, 'savefig.bbox': 'tight',
        'pdf.fonttype': 42, 'ps.fonttype': 42,
    })


def load(src):
    rows = list(csv.DictReader(open(src), delimiter='\t'))
    yes = [r for r in rows if r['verdict'] == 'yes']
    sizes_kb = np.array(sorted(
        st.mean([int(r[t + '_tract_bp_at_locus']) for t in ('fwd', 'rev')]) / 1000
        for r in yes))
    return rows, sizes_kb


def tally(sel):
    """Differing-locus and shared-locus hits over the testable directions."""
    pd = nd = ps = ns = 0
    for r in sel:
        for t in ('fwd', 'rev'):
            if r[t + '_call'] in ('yes', 'no') and r[t + '_n_shared_located']:
                pd += r[t + '_call'] == 'yes'
                nd += 1
                ps += int(r[t + '_n_shared_in_tract'])
                ns += int(r[t + '_n_shared_located'])
    return pd, nd, ps, ns


def subsets_of(rows):
    usable = [r for r in rows if r['verdict'] in ('yes', 'no')]
    bycc = defaultdict(list)
    for r in usable:
        bycc[r['complex']].append(r)
    firsts = [sorted(v, key=lambda r: (int(r['st_a']), int(r['st_b'])))[0]
              for v in bycc.values()]
    return [
        ('All pairs', usable),
        ('No $\\it{tonB}$', [r for r in usable if r['locus'] != 'tonB']),
        ('No CC11', [r for r in usable if r['complex'] != 'CC11']),
        ('Neither', [r for r in usable
                     if r['complex'] != 'CC11' and r['locus'] != 'tonB']),
        ('One per complex', firsts),
        ('One per complex,\nno $\\it{tonB}$',
         [r for r in firsts if r['locus'] != 'tonB']),
    ]


def main():
    rows, sizes_kb = load(SRC)
    labels, diff_pct, shar_pct = [], [], []
    for name, sel in subsets_of(rows):
        pd, nd, ps, ns = tally(sel)
        labels.append(name)
        diff_pct.append(100 * pd / nd)
        shar_pct.append(100 * ps / ns)
        print(f'{name.replace(chr(10), " "):24s} differing {pd:3d}/{nd:3d}   '
              f'shared {ps:4d}/{ns:4d}')

    style()
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(7.2, 3.2),
        gridspec_kw={'width_ratios': [1, 1.0], 'wspace': 0.46})
    fig.subplots_adjust(bottom=0.26, top=0.88)

    bins = np.logspace(np.log10(sizes_kb.min() * 0.9),
                       np.log10(sizes_kb.max() * 1.1), 17)
    ax1.hist(sizes_kb, bins=bins, color=MUTED, edgecolor='white', linewidth=0.5)
    ax1.set_xscale('log')
    ax1.axvline(ST1265, color=FOCAL, linewidth=1.6, zorder=3)
    ax1.set_xlabel('Tract spanning the differing locus (kb)')
    ax1.set_ylabel('Pairs')
    ax1.set_title('754 kb is a common size')
    ax1.set_xticks([50, 100, 500, 1000, 4000])
    ax1.set_xticklabels(['50', '100', '500', '1k', '4k'])
    ax1.margins(y=0.22)
    ymax = ax1.get_ylim()[1]
    ax1.annotate('ST1265, 754 kb\n(72nd percentile)',
                 xy=(ST1265, ymax * 0.62), xytext=(ST1265 * 1.35, ymax * 0.86),
                 color=FOCAL, fontsize=mpl.rcParams['legend.fontsize'],
                 ha='left', va='top', linespacing=1.25,
                 arrowprops=dict(arrowstyle='-', color=FOCAL, linewidth=0.8,
                                 shrinkA=0, shrinkB=2))
    ax1.annotate(f'median {round(st.median(sizes_kb))} kb\nn = {len(sizes_kb)} pairs',
                 xy=(0.03, 0.97), xycoords='axes fraction', va='top', ha='left',
                 fontsize=mpl.rcParams['legend.fontsize'], color=GREY_TXT,
                 linespacing=1.25)

    y = np.arange(len(labels))[::-1]
    h = 0.36
    b1 = ax2.barh(y + h / 2, diff_pct, height=h, color=FOCAL)
    b2 = ax2.barh(y - h / 2, shar_pct, height=h, color=MUTED)
    for yy, v in zip(y + h / 2, diff_pct):
        ax2.text(v + 2, yy, f'{v:.0f}', va='center', ha='left', color=FOCAL,
                 fontsize=mpl.rcParams['legend.fontsize'])
    for yy, v in zip(y - h / 2, shar_pct):
        ax2.text(v + 2, yy, f'{v:.0f}', va='center', ha='left', color=GREY_TXT,
                 fontsize=mpl.rcParams['legend.fontsize'])
    ax2.set_yticks(y)
    ax2.set_yticklabels(labels, fontsize=mpl.rcParams['ytick.labelsize'],
                        linespacing=1.25)
    ax2.set_xlabel('Directions in which the locus fell inside a tract (%)')
    ax2.set_title('The contrast survives every adjustment')
    ax2.set_xlim(0, 100)
    ax2.margins(y=0.06)

    fig.legend([b1, b2], ['Differing locus', 'Six shared loci of the same pair'],
               loc='lower center', bbox_to_anchor=(0.5, 0.0), ncol=2,
               frameon=False, fontsize=mpl.rcParams['legend.fontsize'])
    for ax, letter, dx in ((ax1, 'a', -0.15), (ax2, 'b', -0.33)):
        ax.text(dx, 1.02, letter, transform=ax.transAxes, fontweight='bold',
                fontsize=mpl.rcParams['font.size'] + 1, va='bottom', ha='left')

    fig.savefig(OUT / 'FigureS12.png')
    fig.savefig(OUT / 'FigureS12.pdf')
    plt.close(fig)
    print('written:', OUT / 'FigureS12.png', 'and .pdf')


if __name__ == '__main__':
    main()
