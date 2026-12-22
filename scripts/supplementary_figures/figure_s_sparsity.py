"""
Extended Data Figure S5 (submitted numbering) — sparsity of the scRNA-seq datasets.

  A  GMP-Cor vs fraction of non-zero entries, one point per sample. Same data and
     statistics as the submitted figure (previously made in scripts/new_figures.ipynb).
  B  Violin plots of the gene detection rate per cell, one violin per sample.
     Detection rate of a cell = genes with count > 0 / genes in that sample's matrix.
     Its mean over cells is the fraction of non-zeros on the x-axis of panel A
     (data_metrics.csv differs from the current matrices by <= 0.0004 in the
     sample_* and SHX_biorep2B rows; panel A keeps the published values).

NOTE: figure_s5.py makes the submitted Extended Data Figure S3, not this figure.

Inputs
  results/data_metrics/data_metrics.csv   GMP-Cor (sum_denoised_ev), fraction_non-zero
  ev_data/titles.xlsx                     sample names, order and category, as in
                                          Extended Data Figure S3 (figure_s5.py)
  data_for_paper/<sample>.csv             cell x gene count matrices, used as-is
Outputs (next to this script)
  figure_s_sparsity.pdf, figure_s_sparsity_preview.png
  results/per_cell_distributions/detection_rate_per_cell_summary.csv

Can be run from any directory.
"""
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(os.path.dirname(_HERE))
sys.path.insert(0, os.path.join(_REPO, 'scripts', 'figures'))

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy.stats import spearmanr
from figure_functions import PanelFigure

fsize = 10
METRICS_CSV = os.path.join(_REPO, 'results', 'data_metrics', 'data_metrics.csv')
TITLES_XLSX = os.path.join(_REPO, 'ev_data', 'titles.xlsx')
DATA_DIR = os.path.join(_REPO, 'data_for_paper')
SUMMARY_CSV = os.path.join(_REPO, 'results', 'per_cell_distributions',
                           'detection_rate_per_cell_summary.csv')

# Not in the submitted S5 scatter; excluded from both panels so they show the same samples.
TO_EXCLUDE = ['adam_matrix_filtered.csv', 'deb_Ec_CDS_untreated.csv', 'deb_KP_CDS_untreated.csv']
CATEGORY_COLOR = {'r': 'steelblue', 'd': '#E07B54'}   # as in Extended Data Figure S3
CATEGORY_NAME = {'r': 'Regulated', 'd': 'Dis-Arrest'}


def load_samples():
    """Samples in Extended Data Figure S3 order, with names, GMP-Cor and detection rates."""
    metrics = pd.read_csv(METRICS_CSV, index_col=0)
    metrics = metrics[~metrics['file_name'].isin(TO_EXCLUDE)].set_index('file_name')
    titles = pd.read_excel(TITLES_XLSX)
    titles['file_name'] = titles['file_name'].str.replace('.npy', '.csv', regex=False)
    titles = titles[~titles['file_name'].isin(TO_EXCLUDE)]
    assert set(titles['file_name']) == set(metrics.index), 'sample lists differ'

    samples = []
    for _, row in titles.iterrows():
        f = row['file_name']
        assert row['category'] == metrics.loc[f, 'category'], f
        counts = pd.read_csv(os.path.join(DATA_DIR, f), index_col=0).to_numpy()
        samples.append(dict(file_name=f, title=row['title'], category=row['category'],
                            gmp_cor=metrics.loc[f, 'sum_denoised_ev'],
                            fnz=metrics.loc[f, 'fraction_non-zero'],
                            n_genes=counts.shape[1],
                            rate=(counts > 0).mean(axis=1)))
    return samples


def panel_A(ax, samples):
    x = [s['fnz'] for s in samples]
    y = [s['gmp_cor'] for s in samples]
    ax.scatter(x, y, s=34, alpha=0.85, edgecolors='k', linewidths=0.6, zorder=3,
               color=[CATEGORY_COLOR[s['category']] for s in samples])
    rho, p = spearmanr(x, y)
    print(f'Panel A: n = {len(x)}, Spearman r = {rho:.2f}, p = {p:.2f}')
    ax.text(0.04, 0.95, f'Spearman $r$: {rho:.2f}\n$p$-value: {p:.2f}',
            transform=ax.transAxes, fontsize=fsize - 1, va='top',
            bbox=dict(boxstyle='round,pad=0.4', facecolor='wheat', alpha=0.5))
    ax.set_xlim(0, 0.14)
    ax.set_ylim(-2, 50)
    ax.set_xlabel('Fraction of non-zeros', fontsize=fsize)
    ax.set_ylabel('GMP-Cor', fontsize=fsize)
    ax.tick_params(labelsize=fsize - 1)
    ax.grid(True, linestyle='--', alpha=0.5)
    ax.legend(handles=[Patch(color=CATEGORY_COLOR[c], label=CATEGORY_NAME[c]) for c in 'rd'],
              fontsize=fsize - 1, loc='upper right')


def panel_B(ax, samples):
    pos = np.arange(len(samples))
    logs = [np.log10(s['rate']) for s in samples]      # density estimated on the log scale
    assert all(np.isfinite(d).all() for d in logs), 'a cell with no detected genes'
    vp = ax.violinplot(logs, positions=pos, widths=0.85, showextrema=False, points=200)
    for body, s in zip(vp['bodies'], samples):
        body.set(facecolor=CATEGORY_COLOR[s['category']], edgecolor='none', alpha=0.85)
    for x, d, s in zip(pos, logs, samples):
        q1, med, q3 = np.percentile(d, [25, 50, 75])
        ax.vlines(x, q1, q3, color='k', lw=2)
        ax.scatter(x, med, s=16, color='white', edgecolor='k', lw=0.8, zorder=3)
    ax.set_xticks(pos)
    ax.set_xticklabels([s['title'].replace(' (', '\n(') for s in samples], rotation=45, ha='right',
                       rotation_mode='anchor', fontsize=fsize - 1)
    ticks = [0.001, 0.01, 0.1, 1]
    ax.set_yticks(np.log10(ticks))
    ax.set_yticklabels(['0.001', '0.01', '0.1', '1'], fontsize=fsize - 1)
    ax.set_yticks(np.log10([m * d for d in ticks[:-1] for m in range(2, 10)]), minor=True)
    ax.set_ylim(np.log10(0.0004), 0)
    ax.set_xlim(-0.6, len(samples) - 0.4)
    ax.set_ylabel('Gene detection rate per cell', fontsize=fsize)
    ax.grid(axis='y', linestyle='--', alpha=0.5)
    ax.set_axisbelow(True)


def write_summary(samples):
    rows = []
    for s in samples:
        q = np.percentile(s['rate'], [5, 25, 50, 75, 95])
        rows.append(dict(sample=s['title'], file_name=s['file_name'], category=s['category'],
                         n_cells=len(s['rate']), n_genes=s['n_genes'], mean=s['rate'].mean(),
                         q05=q[0], q25=q[1], median=q[2], q75=q[3], q95=q[4],
                         fraction_nonzero_panel_A=s['fnz'], gmp_cor=s['gmp_cor']))
    out = pd.DataFrame(rows)
    out.to_csv(SUMMARY_CSV, index=False, float_format='%.5g')
    print(out.drop(columns='file_name').round(4).to_string(index=False))


if __name__ == '__main__':
    samples = load_samples()
    pf = PanelFigure(figsize=(7, 7.6), label_offset=(-0.09, 0.02))
    panel_A(pf.add_panel([0.24, 0.60, 0.56, 0.37], label='A'), samples)
    panel_B(pf.add_panel([0.12, 0.155, 0.86, 0.36], label='B'), samples)
    pf.save(os.path.join(_HERE, 'figure_s_sparsity.pdf'))
    pf.fig.savefig(os.path.join(_HERE, 'figure_s_sparsity_preview.png'), dpi=200)
    write_summary(samples)
