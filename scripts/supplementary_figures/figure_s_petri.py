"""
Supplementary figure (new, number to be assigned) — GMP-Cor on PETRI-seq data.
Reviewer 5, comment 2.4.

  A-C  Eigenvalue CCDFs, PETRI-seq exponential cultures 1-3
  D-E  Eigenvalue CCDFs, PETRI-seq stationary cultures 1-2
  F    Eigenvalue CCDF, ProBac-seq exponential (McNulty et al.)
  G    GMP-Cor: bar = first scramble, error bar = range over 10 scrambles
  H    Gene detection rate per cell (genes with count > 0 / genes in the matrix),
       same definition and y-axis as figure_s_sparsity.py panel B

Nothing is recomputed except the detection rates: spectra and GMP-Cor come from the
run petri_seq_rebuttal_figure_20261217_153814 (scripts/petri_seq_rebuttal_figure.py).
The script stops if the matrices, the spectra and the stored values disagree.

Names follow the style of Extended Data Figure S3 (ev_data/titles.xlsx). Colour:
exponential samples are steelblue, as in S3; stationary samples are grey.

Inputs
  results/petri_seq/raw/<RUN>_eigenvalues.npz, results/petri_seq/logs/<RUN>.json
  petri-seq_data/<dataset>.csv     the matrices of that run (cells x genes)
Outputs
  figure_s_petri.pdf, figure_s_petri_preview.png (next to this script)
  results/petri_seq/raw/petri_seq_detection_rate_per_cell_summary.csv

Can be run from any directory.
"""
import json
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
from matplotlib.lines import Line2D
from figure_functions import PanelFigure

fsize = 10
RUN = 'petri_seq_rebuttal_figure_20261217_153814'
OUT = os.path.join(_REPO, 'results', 'petri_seq')
DATA_DIR = os.path.join(_REPO, 'petri-seq_data')
SUMMARY_CSV = os.path.join(OUT, 'raw', 'petri_seq_detection_rate_per_cell_summary.csv')
C_EXP, C_STAT = 'steelblue', 'gray'

# dataset -> name used in the figure
SAMPLES = [
    ('WT_1hr_20220331', 'Exponential 1 (PETRI-seq)'),        # 1 h after dilution
    ('WT_1hr_20220527', 'Exponential 2 (PETRI-seq)'),
    ('wt_1hr_20231016', 'Exponential 3 (PETRI-seq)'),
    ('WT_stat_20220331', 'Stationary 1 (PETRI-seq)'),        # overnight; diluted to give Exponential 1
    ('t4_undil_WT_20210722', 'Stationary 2 (PETRI-seq)'),    # bioreactor, stationary phase
    ('adam_matrix_filtered2', 'Exponential E. coli (McNulty et al)'),   # ProBac-seq, S3 panel A
]


def load_samples():
    with open(os.path.join(OUT, 'logs', RUN + '.json')) as fh:
        rows = {r['dataset']: r for r in json.load(fh)['rows']}
    spectra = np.load(os.path.join(OUT, 'raw', RUN + '_eigenvalues.npz'))
    samples = []
    for name, title in SAMPLES:
        r = rows[name]
        emp, scr = spectra[name + '_empirical'], spectra[name + '_scrambled']
        counts = pd.read_csv(os.path.join(DATA_DIR, name + '.csv'), index_col=0).to_numpy()
        # the three sources must describe the same run
        assert counts.shape == (r['cells'], r['genes']), name
        assert np.isclose((counts > 0).mean(), r['nonzero']), name
        assert np.isclose(np.clip(emp - scr.max(), 0, None).sum(), r['gmp_cor']), name
        samples.append(dict(dataset=name, title=title,
                            color=C_STAT if title.startswith('Stationary') else C_EXP, emp=emp, scr=scr, gmp_cor=r['gmp_cor'],
                            reps=r['gmp_reps'], umi=r['median_mrna_umi'], n_genes=r['genes'],
                            rate=(counts > 0).mean(axis=1)))
    return samples


def panel_ccdf(ax, s, show_xlabel, show_ylabel):
    """Same encoding as figure_s5.py (Extended Data Figure S3)."""
    d1, d2 = np.sort(s['emp'][s['emp'] > 0]), np.sort(s['scr'][s['scr'] > 0])
    c1, c2 = 1 - np.arange(len(d1)) / len(d1), 1 - np.arange(len(d2)) / len(d2)
    noise = d1 < d2[-1]
    ax.loglog(d1[noise], c1[noise], '.-', color='darkgray', alpha=0.7, markersize=2)
    ax.loglog(d1[~noise], c1[~noise], '.-', color=s['color'], markersize=2)
    ax.loglog(d2, c2, '.-', color='black', alpha=0.5, markersize=2)
    ax.axvline(d2[-1], color='k', linestyle='--', alpha=0.6)
    ax.set_xlim(0.1, 30)
    ax.set_title(s['title'], fontsize=fsize - 2, pad=3)
    ax.tick_params(labelsize=fsize - 3, pad=1)
    if show_xlabel:
        ax.set_xlabel(r'$\lambda$', fontsize=fsize - 1, labelpad=0)
    if show_ylabel:
        ax.set_ylabel('CCDF', fontsize=fsize - 1, labelpad=0)
    ax.text(0.04, 0.05, f"GMP-Cor: {s['gmp_cor']:.1f}", transform=ax.transAxes, fontsize=fsize - 2,
            weight='bold', va='bottom',
            bbox=dict(boxstyle='round,pad=0.3', facecolor=s['color'], alpha=0.5, edgecolor='none'))


def _sample_axis(ax, samples):
    ax.set_xticks(range(len(samples)))
    ax.set_xticklabels([s['title'].replace(' (', '\n(') for s in samples], rotation=45, ha='right',
                       rotation_mode='anchor', fontsize=fsize - 2)
    ax.set_xlim(-0.6, len(samples) - 0.4)
    ax.tick_params(axis='y', labelsize=fsize - 2)
    ax.grid(axis='y', linestyle='--', alpha=0.5)
    ax.set_axisbelow(True)


def panel_gmp(ax, samples):
    for i, s in enumerate(samples):
        g = s['gmp_cor']
        ax.bar(i, g, width=0.65, color=s['color'], alpha=0.85)
        ax.errorbar(i, g, yerr=[[g - min(s['reps'])], [max(s['reps']) - g]], color='k', lw=1.2,
                    capsize=3, zorder=3, clip_on=False)
    _sample_axis(ax, samples)
    ax.set_ylim(0, 16)
    ax.set_ylabel('GMP-Cor', fontsize=fsize)


def panel_detection(ax, samples):
    logs = [np.log10(s['rate']) for s in samples]      # density estimated on the log scale
    assert all(np.isfinite(d).all() for d in logs), 'a cell with no detected genes'
    vp = ax.violinplot(logs, positions=range(len(samples)), widths=0.85, showextrema=False, points=200)
    for body, s in zip(vp['bodies'], samples):
        body.set(facecolor=s['color'], edgecolor='none', alpha=0.85)
    for x, d in enumerate(logs):
        q1, med, q3 = np.percentile(d, [25, 50, 75])
        ax.vlines(x, q1, q3, color='k', lw=2)
        ax.scatter(x, med, s=16, color='white', edgecolor='k', lw=0.8, zorder=3)
    _sample_axis(ax, samples)
    ticks = [0.001, 0.01, 0.1, 1]
    ax.set_yticks(np.log10(ticks))
    ax.set_yticklabels(['0.001', '0.01', '0.1', '1'])
    ax.set_yticks(np.log10([m * d for d in ticks[:-1] for m in range(2, 10)]), minor=True)
    ax.set_ylim(np.log10(0.0004), 0)
    ax.set_ylabel('Gene detection rate per cell', fontsize=fsize)


def write_summary(samples):
    out = pd.DataFrame([dict(sample=s['title'], dataset=s['dataset'], n_cells=len(s['rate']),
                             n_genes=s['n_genes'], median_mrna_umi=s['umi'], mean=s['rate'].mean(),
                             **{f'q{q:02d}': np.percentile(s['rate'], q) for q in (5, 25, 50, 75, 95)},
                             gmp_cor=s['gmp_cor'], gmp_cor_min=min(s['reps']), gmp_cor_max=max(s['reps']))
                        for s in samples])
    out.to_csv(SUMMARY_CSV, index=False, float_format='%.5g')
    print(out.drop(columns='dataset').round(4).to_string(index=False))


if __name__ == '__main__':
    samples = load_samples()
    W, H = 7.5, 7.9
    pf = PanelFigure(figsize=(W, H), label_offset=(-0.055, 0.025))
    for i, s in enumerate(samples):
        r, c = divmod(i, 3)
        rect = [0.075 + 0.32 * c, 0.745 - 0.245 * r, 0.255, 0.18]
        panel_ccdf(pf.add_panel(rect), s, show_xlabel=(r == 1), show_ylabel=(c == 0))
    pf.fig.legend(handles=[
        Line2D([], [], marker='.', color='darkgray', label='spurious'),
        Line2D([], [], marker='.', color=C_EXP, label='signal'),
        Line2D([], [], marker='.', color='black', alpha=0.5, label='scrambled'),
        Line2D([], [], ls='--', color='k', alpha=0.6, label=r'$\lambda_\mathrm{max}^\mathrm{scr}$')],
        loc='upper center', bbox_to_anchor=(0.52, 1.0), ncol=4, fontsize=fsize - 2, frameon=False)
    panel_gmp(pf.add_panel([0.09, 0.135, 0.38, 0.27]), samples)
    panel_detection(pf.add_panel([0.60, 0.135, 0.38, 0.27]), samples)
    pf.save(os.path.join(_HERE, 'figure_s_petri.pdf'))
    pf.fig.savefig(os.path.join(_HERE, 'figure_s_petri_preview.png'), dpi=200)
    write_summary(samples)
