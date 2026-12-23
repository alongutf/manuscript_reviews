"""
Supplementary figure (new, number to be assigned) — GMP-Cor on different platforms.
Reviewer 5, comment 2.4. Extends the former figure_s_petri.py with MATQ-seq.

  A-C  Eigenvalue CCDFs, PETRI-seq (split-pool) exponential cultures 1-3
  D-E  Eigenvalue CCDFs, PETRI-seq stationary cultures 1-2
  F    Eigenvalue CCDF, ProBac-seq (droplet) exponential (McNulty et al.)
  G-J  Eigenvalue CCDFs, MATQ-seq (plate) Salmonella, four growth phases; log-transformed counts, 800 genes
  K    GMP-Cor of A-J. Bar = value shown in A-J, error bar = range over 10 scrambles. The matrices differ in size
       (PETRI-seq and ProBac-seq about 1,000 cells x 1,463-2,007 genes; MATQ-seq 91-95 x 800), and only MATQ-seq is log-transformed.
  L    Gene detection rate per cell: genes detected / genes in the matrix, about 2,000 most expressed coding genes for
       every sample (MATQ-seq: 2,000 genes, detected = more than 5 reads; others: at least 1 UMI)

Spectra and GMP-Cor are read from stored runs and checked against each other; only detection rates are computed here:
  A-F     petri_seq_rebuttal_figure_20261217_153814 (scripts/petri_seq_rebuttal_figure.py)
  G-K     matq_seq_log_only_800genes_20261223_100738 (scripts/matq_seq_log_only_800genes.py), scale `log`
  L       platform_matched_gmp_cor_20261223_095554 (scripts/platform_matched_gmp_cor.py), only the MATQ-seq detection
          rate per cell

Names follow the style of Extended Data Figure S3 (ev_data/titles.xlsx). Colour: exponential samples are steelblue,
as in S3; stationary samples are grey. Eigenvalues above the threshold are always steelblue.

Outputs
  figure_s_platforms.pdf, figure_s_platforms_preview.png (next to this script)
  results/platform_comparison/raw/platform_detection_rate_per_cell_summary.csv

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
MATQ_RUN = 'matq_seq_log_only_800genes_20261223_100738'
MATCHED_RUN = 'platform_matched_gmp_cor_20261223_095554'
MATQ_OUT = os.path.join(_REPO, 'results', 'matq_seq')
PLAT_OUT = os.path.join(_REPO, 'results', 'platform_comparison')
SUMMARY_CSV = os.path.join(PLAT_OUT, 'raw', 'platform_detection_rate_per_cell_summary.csv')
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

MATQ = [
    ('EEP', 'Early exponential (MATQ-seq)'),     # OD 0.1
    ('MEP', 'Mid-exponential (MATQ-seq)'),       # OD 0.3
    ('LEP', 'Late exponential (MATQ-seq)'),      # OD 1.0
    ('ESP', 'Early stationary (MATQ-seq)'),      # OD 2.0
]


def load_matq():
    run = pd.read_csv(os.path.join(MATQ_OUT, 'raw', MATQ_RUN + '.csv')).set_index(['phase', 'scale'])
    spectra = np.load(os.path.join(MATQ_OUT, 'raw', MATQ_RUN + '_eigenvalues.npz'))
    det = pd.read_csv(os.path.join(PLAT_OUT, 'raw', MATCHED_RUN + '_matq_detection.csv'))
    samples = []
    for name, title in MATQ:
        r, emp = run.loc[(name, 'log')], spectra[name + '__eig']
        rate = det.loc[det['phase'] == name, 'rate_top2000'].to_numpy()
        assert len(rate) == r['n_cells'] and r['n_genes'] == 800, name
        assert np.isclose(np.clip(emp - r['threshold'], 0, None).sum(), r['gmp_cor']), name
        samples.append(dict(dataset=name, title=title, color=C_STAT if 'stationary' in title else C_EXP,
                            emp=emp[emp > 1e-9], scr=spectra[name + '__eig_scr'][spectra[name + '__eig_scr'] > 1e-9],
                            threshold=r['threshold'], xmin=2, gmp_cor=r['gmp_cor'], rate=rate, n_genes=2000, umi=np.nan,
                            reps=spectra[name + '__gmp_reps'].tolist()))
    return samples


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
    thr = s.get('threshold', d2[-1])
    noise = d1 < thr
    ax.loglog(d1[noise], c1[noise], '.-', color='darkgray', alpha=0.7, markersize=2)
    ax.loglog(d1[~noise], c1[~noise], '.-', color=C_EXP, markersize=2)
    ax.loglog(d2, c2, '.-', color='black', alpha=0.5, markersize=2)
    ax.axvline(thr, color='k', linestyle='--', alpha=0.6)
    ax.set_xlim(s.get('xmin', 0.1), 34 if 'xmin' in s else 30)
    if 'xmin' in s:                                    # less than two decades: label the axis with plain numbers
        ax.set_xticks([2, 5, 10, 20], ['2', '5', '10', '20'])
        ax.set_xticks([3, 4, 6, 7, 8, 9, 30], [''] * 7, minor=True)
    ax.set_title(s['title'], fontsize=fsize - 2, pad=3)
    ax.tick_params(labelsize=fsize - 3, pad=1)
    if show_xlabel:
        ax.set_xlabel(r'$\lambda$', fontsize=fsize - 1, labelpad=0)
    if show_ylabel:
        ax.set_ylabel('CCDF', fontsize=fsize - 1, labelpad=0)
    ax.text(0.04, 0.24, f"n = {len(s['rate']):,} cells", transform=ax.transAxes, fontsize=fsize - 2.5, va='bottom')
    ax.text(0.04, 0.05, f"GMP-Cor: {s['gmp_cor']:.1f}", transform=ax.transAxes, fontsize=fsize - (3 if 'xmin' in s else 2),
            weight='bold', va='bottom',
            bbox=dict(boxstyle='round,pad=0.3', facecolor=s['color'], alpha=0.5, edgecolor='none'))


def _sample_axis(ax, samples):
    ax.set_xticks(range(len(samples)))
    ax.set_xticklabels([s['title'].replace(' (', '\n(').replace('Early ', 'Early\n').replace('Late ', 'Late\n').replace('Mid-', 'Mid-\n')
                        .replace(' E. coli', '\nE. coli').replace('Exponential ', 'Exponential\n')
                        .replace('Stationary ', 'Stationary\n').replace('McNulty et al', 'McNulty\net al') for s in samples], fontsize=fsize - 3, rotation=0, ha='center', rotation_mode='default')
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
    ax.set_ylim(0, 25)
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
    ax.set_ylabel('Gene detection\nrate per cell', fontsize=fsize - 1, labelpad=1)


def write_summary(samples):
    out = pd.DataFrame([dict(sample=s['title'], dataset=s['dataset'], n_cells=len(s['rate']),
                             n_genes=s['n_genes'], median_mrna_umi=s['umi'], mean=s['rate'].mean(),
                             **{f'q{q:02d}': np.percentile(s['rate'], q) for q in (5, 25, 50, 75, 95)},
                             gmp_cor=s['gmp_cor'], gmp_cor_min=min(s['reps']), gmp_cor_max=max(s['reps']))
                        for s in samples])
    out.to_csv(SUMMARY_CSV, index=False, float_format='%.5g')
    print(out.drop(columns='dataset').round(4).to_string(index=False))


if __name__ == '__main__':
    samples, matq = load_samples(), load_matq()
    W, H = 7.5, 10.2
    pf = PanelFigure(figsize=(W, H), label_offset=(-0.055, 0.019))
    for i, s in enumerate(samples):
        r, c = divmod(i, 3)
        panel_ccdf(pf.add_panel([0.075 + 0.32 * c, 0.828 - 0.163 * r, 0.255, 0.122]), s,
                   show_xlabel=(r == 1), show_ylabel=(c == 0))
    for c, s in enumerate(matq):
        ax = pf.add_panel([0.075 + 0.238 * c, 0.482, 0.18, 0.115])
        panel_ccdf(ax, s, show_xlabel=True, show_ylabel=(c == 0))
        ax.set_title(s['title'].replace(' (', '\n('), fontsize=fsize - 2, pad=3)
    pf.fig.legend(handles=[
        Line2D([], [], marker='.', color='darkgray', label='spurious'),
        Line2D([], [], marker='.', color=C_EXP, label='signal'),
        Line2D([], [], marker='.', color='black', alpha=0.5, label='scrambled'),
        Line2D([], [], ls='--', color='k', alpha=0.6, label=r'$\lambda_\mathrm{max}^\mathrm{scr}$')],
        loc='upper center', bbox_to_anchor=(0.52, 1.0), ncol=4, fontsize=fsize - 2, frameon=False)
    panel_gmp(pf.add_panel([0.105, 0.285, 0.875, 0.135]), samples + matq)
    panel_detection(pf.add_panel([0.105, 0.06, 0.875, 0.135]), samples + matq)
    pf.save(os.path.join(_HERE, 'figure_s_platforms.pdf'))
    pf.fig.savefig(os.path.join(_HERE, 'figure_s_platforms_preview.png'), dpi=200)
    write_summary(samples + matq)
