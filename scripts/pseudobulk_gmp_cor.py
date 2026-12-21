"""
Pseudobulk GMP-Cor at fixed alpha = p/N (Reviewer #3, comment 3.8; analysis C5 in
documents/second_revision/responses/rebuttal2_response_suggestions.md). Quick directional test.

Question
--------
Does GMP-Cor computed on pseudobulk samples (sums of m cells) behave like the
single-cell value, and does the Reg > Dis contrast survive, grow, or vanish as
cells are pooled?

Design
------
For each published matrix (data_for_paper/, n ~ 1000 cells):
  * pooling size m in M_VALUES; cells are randomly partitioned into N = n // m
    groups and raw counts summed within each group -> N pseudo-samples.
  * gene panel: m = 1 uses the full published matrix (all genes, alpha ~ 2).
    For m > 1, the top p = ALPHA * N genes by dispersion (var/mean, the
    highly-variable rule of AnnMat.filter_by_gene_dispersion), ranked once on the
    full single-cell matrix (nested panels). alpha = p/N = 2 at every m.
  * control arm ("single-cell, matched"): N cells drawn at random, same p genes,
    no pooling. Same N, same p, same alpha as the pseudobulk arm, so the
    difference between the two arms is the effect of pooling alone.
  * GMP-Cor = sum(max(lambda_i - lambda*_scr, 0)) via src.simulations.gmp_cor
    (get_eig_dist, norm_sum=50) -- same as every other GMP-Cor in the project.
    Reported also per gene (GMP-Cor / p) because GMP-Cor is extensive in p.

With --all-genes, every m uses the full panel (p fixed, alpha = p/N grows);
the control arm is then N random single cells on the full panel.

Outputs: results/pseudobulk_gmp_cor/{logs,raw,figures}/pseudobulk_gmp_cor_<ts>.*
"""
import os
import sys
import io
import json
import datetime
import contextlib

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from src.simulations import gmp_cor  # noqa: E402

PAPER = os.path.join(ROOT, 'data_for_paper')
DATASETS = {  # file -> (label, condition)
    'sample_13b_filtered.csv': ('reg1 (13b)', 'Reg-Arrest'),
    'sample_15b_filtered.csv': ('reg2 (15b)', 'Reg-Arrest'),
    'sample_2b_filtered.csv': ('reg3 (2b)', 'Reg-Arrest'),
    'sample_13a_filtered.csv': ('dis1 (13a)', 'Dis-Arrest'),
    'sample_15a_filtered.csv': ('dis2 (15a)', 'Dis-Arrest'),
    'VapC_biorep_tONA_filtered.csv': ('VapC tON', 'Dis-Arrest'),
    'Expira_biorep_t0A_filtered.csv': ('Exp t0', 'Exponential'),
}
M_VALUES = [1, 2, 5, 10, 20]
ALPHA = 2.0
# --all-genes: keep the full gene panel at every m (p fixed, alpha = p/N grows with m)
ALL_GENES = '--all-genes' in sys.argv
N_DRAWS = 4
# --draws K overrides the number of random partitions / cell draws per m
if '--draws' in sys.argv:
    N_DRAWS = int(sys.argv[sys.argv.index('--draws') + 1])
NORM_SUM = 50
SEED = 0
# No genes are dropped: data_for_paper matrices are the full manuscript gene panel.
# Only pandas 'Unnamed: k' artefact columns (not genes) are removed, if present.

OUT = os.path.join(ROOT, 'results', 'pseudobulk_gmp_cor')
STEM = 'pseudobulk_gmp_cor_allgenes' if ALL_GENES else 'pseudobulk_gmp_cor'


def load(fname):
    d = pd.read_csv(os.path.join(PAPER, fname), index_col=0).fillna(0.0)
    drop = [c for c in d.columns if str(c).startswith('Unnamed')]
    return d.drop(columns=drop).to_numpy(float), drop


def quiet_gmp(mat):
    with contextlib.redirect_stdout(io.StringIO()):  # get_eig_dist prints shapes
        return gmp_cor(mat, norm=True, norm_sum=NORM_SUM)


def run_dataset(X, label, cond, rng):
    n = X.shape[0]
    mean = X.mean(axis=0)
    disp = X.var(axis=0) / np.where(mean > 0, mean, np.inf)
    order = np.argsort(disp)[::-1]  # highly variable rule: genes ranked by dispersion
    recs = []
    for m in M_VALUES:
        N = n // m
        # m=1: full matrix (all genes); m>1: top p = ALPHA*N genes by dispersion
        p = X.shape[1] if (m == 1 or ALL_GENES) else min(int(round(ALPHA * N)), X.shape[1])
        genes = order[:p]
        for draw in range(N_DRAWS):
            perm = rng.permutation(n)[:N * m]
            pb = X[perm].reshape(N, m, -1).sum(axis=1)[:, genes]
            sc = X[rng.choice(n, N, replace=False)][:, genes]
            for arm, mat in (('pseudobulk', pb), ('single-cell, matched', sc)):
                r = quiet_gmp(mat)
                recs.append(dict(dataset=label, condition=cond, arm=arm, m=m, N=N,
                                 p=p, draw=draw,
                                 mean_detected_frac=float((mat > 0).mean()),
                                 **r))
        g = pd.DataFrame([x for x in recs if x['m'] == m])
        print(f'  {label:<11} m={m:<3} N={N:<5} p={p:<4} '
              + '  '.join(f'{a}: {g[g.arm == a].gmp_cor.mean():7.2f}'
                          for a in ('pseudobulk', 'single-cell, matched')))
    return recs


def make_figure(summ, path_svg, path_png):
    colors = {'Reg-Arrest': '#1f77b4', 'Dis-Arrest': '#d62728', 'Exponential': '#2ca02c'}
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))
    for ax, (col, ylab) in zip(axes, [('gmp_cor', 'GMP-Cor'),
                                      ('gmp_cor_per_gene', 'GMP-Cor / p'),
                                      ('lam_ratio', r'$\lambda_{max}/\lambda^{scr}_{max}$')]):
        for (ds, arm), g in summ.groupby(['dataset', 'arm']):
            c = colors[g.condition.iloc[0]]
            ls = '-' if arm == 'pseudobulk' else ':'
            mk = 'o' if arm == 'pseudobulk' else 's'
            ax.errorbar(g.m, g[col + '_mean'], yerr=g[col + '_sd'], color=c, ls=ls,
                        marker=mk, ms=4, capsize=2, alpha=0.8)
        ax.set_xscale('log')
        ax.set_xticks(M_VALUES)
        ax.set_xticklabels(M_VALUES)
        ax.set_xlabel('cells pooled per sample (m)')
        ax.set_ylabel(ylab)
        if col == 'lam_ratio':
            ax.axhline(1, color='k', lw=0.6, ls='--')
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=c, label=k) for k, c in colors.items()]
    h += [Line2D([], [], color='gray', ls='-', marker='o', label='pseudobulk'),
          Line2D([], [], color='gray', ls=':', marker='s', label='single-cell, same N and p')]
    axes[0].legend(handles=h, fontsize=8)
    fig.suptitle('Pseudobulk GMP-Cor, full gene panel at every m (alpha = p/N grows)'
                 if ALL_GENES else
                 f'Pseudobulk GMP-Cor at fixed alpha = p/N = {ALPHA} '
                 f'(N = n/m pseudo-samples, m>1: top-p genes by dispersion)', fontsize=11)
    fig.tight_layout()
    fig.savefig(path_svg, bbox_inches='tight')
    fig.savefig(path_png, dpi=150, bbox_inches='tight')
    plt.close(fig)


def main():
    for sub in ('logs', 'raw', 'figures'):
        os.makedirs(os.path.join(OUT, sub), exist_ok=True)
    ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    base = f'{STEM}_{ts}'
    paths = dict(json=os.path.join(OUT, 'logs', base + '.json'),
                 csv=os.path.join(OUT, 'raw', base + '.csv'),
                 txt=os.path.join(OUT, 'raw', base + '.txt'),
                 svg=os.path.join(OUT, 'figures', base + '.svg'),
                 png=os.path.join(OUT, 'figures', base + '.png'))
    rng = np.random.default_rng(SEED)
    recs, dropped, shapes = [], {}, {}
    for f, (label, cond) in DATASETS.items():
        X, drop = load(f)
        dropped[f], shapes[f] = drop, list(X.shape)
        print(f'{label}: {X.shape}, dropped {drop}')
        recs += run_dataset(X, label, cond, rng)
    df = pd.DataFrame(recs)
    df['lam_ratio'] = df.lambda_max / df.lambda_max_scrambled
    summ = (df.groupby(['condition', 'dataset', 'arm', 'm', 'N', 'p'])
              [['gmp_cor', 'gmp_cor_per_gene', 'lam_ratio', 'n_modes_above_threshold',
                'mean_detected_frac']]
              .agg(['mean', 'std']))
    summ.columns = [f'{a}_{"sd" if b == "std" else b}' for a, b in summ.columns]
    summ = summ.reset_index()
    df.to_csv(paths['csv'], index=False)
    make_figure(summ, paths['svg'], paths['png'])

    # condition-level table: mean over datasets of per-dataset means
    cond = (summ.groupby(['arm', 'condition', 'm'])
                [['gmp_cor_mean', 'gmp_cor_per_gene_mean', 'lam_ratio_mean']].mean()
                .reset_index())
    lines = ['PSEUDOBULK GMP-COR, ' + ('FULL GENE PANEL' if ALL_GENES else 'FIXED ALPHA'), f'timestamp {ts}',
             f'alpha={ALPHA}, m={M_VALUES}, draws={N_DRAWS}, norm_sum={NORM_SUM}, seed={SEED}',
             '', 'Per dataset (mean +/- sd over draws):',
             summ.to_string(index=False, float_format=lambda v: f'{v:.3f}'),
             '', 'Condition means:',
             cond.to_string(index=False, float_format=lambda v: f'{v:.3f}')]
    open(paths['txt'], 'w', encoding='utf-8').write('\n'.join(lines) + '\n')
    json.dump(dict(script=os.path.abspath(__file__), timestamp=ts, datasets=DATASETS,
                   shapes=shapes, dropped_columns=dropped, m_values=M_VALUES,
                   alpha=ALPHA, n_draws=N_DRAWS, norm_sum=NORM_SUM, seed=SEED,
                   all_genes=ALL_GENES,
                   gene_selection=('full panel at every m' if ALL_GENES else
                                   'm=1 full matrix; m>1 top-p by dispersion var/mean on full sc matrix (nested)'),
                   control_arm='N random single cells, same p genes',
                   per_draw=df.to_dict(orient='records'),
                   summary=summ.to_dict(orient='records'), paths=paths),
              open(paths['json'], 'w', encoding='utf-8'), indent=1, default=str)
    print('\n'.join(lines[-1:]) if False else cond.to_string(index=False))
    print(paths)


if __name__ == '__main__':
    main()
