"""
Figure 2 (EJHG resubmission): genome-wide admixture-mapping Manhattan plots,
rebuilt from the summary statistics (P_info_{ancestry}.tsv) in the layout and
style of the figure drafted by J. Abante (fig2.py), which cropped the old PNG.

- 3 x 2 panels: AFR, EAS / WAS, NAT / EUR, SAS (titles "<ANC>-like").
- Backdrop: raw p of every lambda-retained phenotype of that ancestry,
  alternating grey per chromosome (rasterised at 600 dpi: ~1.5 M points/panel);
  axes, text, threshold line and highlighted windows are vector.
- xMHC (chr6:25,726,063-33,400,644, hg19): every overlapping window is beige
  and never highlighted.
- Highlighted: the BY-declared windows (BY <= 0.20, FP<=1 rule, as in
  post_processing_functions.py) of the 7 associations outside the xMHC,
  coloured by ancestry. Significant ones are labelled in bold; suggestive ones
  are circled and labelled in italics.
- Dashed line: exact per-combination Bonferroni threshold, -log10(0.05/20,726).

Usage: python fig2_manhattan_EJHG.py <out.png>   (also writes .pdf and .svg)
"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from statsmodels.stats.multitest import multipletests

matplotlib.rcParams.update({'svg.fonttype': 'none', 'pdf.fonttype': 42,
                            'font.family': 'sans-serif',
                            'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans']})

GEN = '/private/groups/ioannidislab/smeriglio/out_cleaned_codes/post_processing_files/ukbb'
META = {'#CHROM', 'POS', 'ABS_POS', 'end_POS'}
M_WINDOWS = 20726
BONF = -np.log10(0.05 / M_WINDOWS)
XMHC = (6, 25_726_063, 33_400_644)
COL = {"EUR": "#0072B2", "SAS": "#CC79A7", "AFR": "#D55E00", "EAS": "#009E73",
       "WAS": "#E69F00", "NAT": "#56B4E9"}
CHR_COLORS = ['#333333', '#aaaaaa']
MHC_POINT = '#d9cbb0'
MHC_BAND = '#ececec'
LABEL_CHROMS = {1, 5, 9, 13, 17, 21}

# panel order, as in the drafted figure
PANELS = ['AFR', 'EAS', 'WAS', 'NAT', 'EUR', 'SAS']
# associations outside the xMHC: (ancestry, phenotype codes, chromosome, label, status, label side)
HITS = [
    ('AFR', ['HC1574', 'HC326'], 5, 'MI / heart attack', 'main', 'right'),
    ('EAS', ['HC964'], 20, 'AF', 'main', 'up'),
    ('EAS', ['HC1158'], 17, 'dermatitis', 'sugg', 'left'),
    ('WAS', ['HC164'], 7, 'gastric reflux', 'main', 'right'),
    ('NAT', ['HC964'], 6, 'AF', 'sugg', 'right'),
    ('EUR', ['HC937'], 10, 'angina', 'sugg', 'left'),
]


def by_declared(p):
    """BY-declared windows: BY <= 0.20, ranked by raw p, top k with k * BY_(k) <= 1
    (exactly k windows; same rule as post_processing_functions.by_fp1_select)."""
    ok = p.notna().values
    out = np.zeros(len(p), bool)
    vals = p.values[ok]
    reject, by_p, _, _ = multipletests(vals, alpha=0.20, method='fdr_by')
    order = np.argsort(vals, kind='stable')
    k_max = 0
    for k in range(1, int(reject.sum()) + 1):
        if by_p[order[k - 1]] * k <= 1:
            k_max = k
        else:
            break
    tmp = np.zeros(ok.sum(), bool)
    tmp[order[:k_max]] = True
    out[ok] = tmp
    return out


def in_xmhc(d):
    return ((d['#CHROM'] == XMHC[0]) & (d['POS'] < XMHC[2]) & (d['end_POS'] > XMHC[1])).values


def panel(ax, anc, first_col):
    d = pd.read_csv(f'{GEN}/P_info_{anc}.tsv', sep='\t')
    phenos = [c for c in d.columns if c not in META]
    mhc = in_xmhc(d)
    x = d['ABS_POS'].values
    ymax = 0.0

    # xMHC band (exact extent)
    c6 = d[d['#CHROM'] == XMHC[0]]
    off = (c6['ABS_POS'] - c6['POS']).iloc[0]
    ax.axvspan(XMHC[1] + off, XMHC[2] + off, color=MHC_BAND, lw=0, zorder=0)

    # backdrop: all phenotypes, raw p
    for chrom in sorted(d['#CHROM'].unique()):
        rows = (d['#CHROM'] == chrom).values
        for mask, colr in ((rows & ~mhc, CHR_COLORS[int(chrom) % 2]), (rows & mhc, MHC_POINT)):
            if not mask.any():
                continue
            xs = np.tile(x[mask], len(phenos))
            ys = np.concatenate([d.loc[mask, p].values for p in phenos])
            good = np.isfinite(ys) & (ys > 0)
            yl = -np.log10(ys[good])
            ymax = max(ymax, yl.max())
            ax.scatter(xs[good], yl, s=0.6, c=colr, lw=0, rasterized=True, zorder=1)

    # highlighted windows outside the xMHC
    labels = []
    for a, codes, chrom, lab, st, side in HITS:
        if a != anc:
            continue
        sel = np.zeros(len(d), bool)
        best = (None, -1)
        for code in codes:
            s = by_declared(d[code]) & (d['#CHROM'] == chrom).values & ~mhc
            sel |= s
            yl = -np.log10(d.loc[s, code].values)
            ax.scatter(x[s], yl, s=7, c=COL[anc], lw=0, zorder=3)
            if len(yl) and yl.max() > best[1]:
                i = np.argmax(yl)
                best = (x[s][i], yl[i])
        labels.append((best, lab, st, side))

    ax.axhline(BONF, ls='--', lw=0.8, color='#222', zorder=4)
    top = max(ymax, BONF) * 1.16
    ax.set_ylim(0, top)
    span = x.max() - x.min()
    ax.set_xlim(x.min() - 0.01 * span, x.max() + 0.01 * span)
    for (px, py), lab, st, side in labels:
        dx = {'right': 0.05, 'left': -0.05, 'up': -0.01}[side] * span
        tx, ty = px + dx, py + 0.09 * top
        ha = {'right': 'left', 'left': 'right', 'up': 'center'}[side]
        if st == 'main':
            ax.annotate(lab, (px, py), xytext=(tx, ty), fontsize=6.5, weight='bold', ha=ha,
                        va='bottom', arrowprops=dict(arrowstyle='-', lw=0.5, color='k'), zorder=5)
        else:
            ax.scatter([px], [py], s=110, facecolors='none', edgecolors='#555',
                       linewidths=0.9, linestyles=':', zorder=5)
            ax.annotate(lab + ' (suggestive)', (px, py), xytext=(tx, ty), fontsize=6.5, style='italic',
                        color='#555', ha=ha, va='bottom',
                        arrowprops=dict(arrowstyle='-', lw=0.5, color='#555'), zorder=5)

    # chromosome ticks
    ticks, tl = [], []
    for chrom, g in d.groupby('#CHROM'):
        ticks.append(g['ABS_POS'].mean())
        tl.append(str(int(chrom)) if int(chrom) in LABEL_CHROMS else '')
    ax.set_xticks(ticks, tl, fontsize=7)
    ax.tick_params(axis='y', labelsize=7)
    if first_col:
        ax.set_ylabel(r'$-\log_{10}(p)$', fontsize=8)
    ax.set_title(f'{anc}-like', fontsize=9, weight='bold', pad=4)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)


def main(out):
    fig, axes = plt.subplots(3, 2, figsize=(7.08, 8.2))
    for i, (ax, anc) in enumerate(zip(axes.flat, PANELS)):
        panel(ax, anc, first_col=(i % 2 == 0))
        print(f'  {anc} done')
    h = [Line2D([], [], ls='--', color='#222', lw=1,
                label=f'Bonferroni, 0.05/20,726 windows (−log10 p = {BONF:.2f})'),
         Line2D([], [], marker='o', ls='', mfc='none', mec='#555', ms=7,
                label='Suggestive: fewer than 5 contiguous windows below the Bonferroni threshold'),
         Line2D([], [], marker='s', ls='', color=MHC_POINT, ms=6, label='xMHC windows (not interpreted)')]
    fig.legend(handles=h, loc='lower center', ncol=1, fontsize=7, frameon=False)
    fig.text(0.5, 0.112, 'Chromosome', ha='center', fontsize=8)
    plt.subplots_adjust(left=0.08, right=0.98, top=0.96, bottom=0.15, hspace=0.42, wspace=0.18)
    base = os.path.splitext(out)[0]
    fig.savefig(base + '.png', dpi=400)
    fig.savefig(base + '.pdf', dpi=600)
    fig.savefig(base + '.svg', dpi=600)
    s = open(base + '.svg').read()
    open(base + '.svg', 'w').write(s.replace('Liberation Sans', 'Arial'))
    print('written', base + '.{png,pdf,svg}')


if __name__ == '__main__':
    main(sys.argv[1])
