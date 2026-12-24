"""
Figure for rare_subtle_subpopulation_run.py (exploratory).
Top row: GMP-Cor of the mixture against the size of the minority. Bottom row: how well the best of
the 10 leading principal components separates the minority from the majority.

Usage: python simulations/rare_subtle_subpopulation_plot.py [log.json]   (default: newest log)
"""
import os
import sys
import glob
import json

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_RES = os.path.join(_REPO, 'results', 'simulation_results')
INK, INK2, GRID = '#191919', '#666666', '#e4e4e4'
RAMP = ['#84b9f3', '#519ced', '#2370cd', '#0e3d7e']
CAT = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac']
# published values, results/data_metrics/data_metrics.csv: Reg-Arrest 13b, 15b, 2b;
# Dis-Arrest 13a, 15a, SHX 2A, 2B, 4A, 6A, VapC overnight
REG, DIS = (21.9, 38.1), (0.0, 9.6)

# title, majority, [(arm, label, colour, marker, line style)]
PANELS = [
    ('Different wiring', 'coordinated',
     [(f'rewire {q}%', f'{q}% of genes rewired', c, 'o', '-') for q, c in zip((10, 25, 50, 100), RAMP)]),
    ('Different expression', 'coordinated',
     [('expr 10% x2', '10% of genes, 2-fold', RAMP[1], 's', '--'),
      ('expr 50% x2', '50% of genes, 2-fold', RAMP[1], 'o', '-'),
      ('expr 10% x8', '10% of genes, 8-fold', RAMP[3], 's', '--'),
      ('expr 50% x8', '50% of genes, 8-fold', RAMP[3], 'o', '-')]),
    ('Both, or no wiring', 'coordinated',
     [('rewire 25% + expr 10% x2', '25% rewired + 10% 2-fold', CAT[0], 'o', '-'),
      ('rewire 100% + expr 50% x8', '100% rewired + 50% 8-fold', CAT[1], 's', '-'),
      ('wiring lost', 'weakly correlated minority', CAT[2], '^', '-')]),
    ('Weakly correlated majority', 'weak',
     [('wiring gained', 'coordinated minority', CAT[0], 'o', '-'),
      ('expr 10% x8', '10% of genes, 8-fold', CAT[1], 's', '-'),
      ('expr 50% x2', '50% of genes, 2-fold', CAT[2], '^', '-'),
      ('expr 50% x8', '50% of genes, 8-fold', CAT[3], 'D', '-'),
      ('wiring gained + expr 50% x8', 'coordinated + 50% 8-fold', CAT[4], 'v', '-')]),
]


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else sorted(
        glob.glob(os.path.join(_RES, 'logs', 'rare_subtle_subpopulation_*.json')))[-1]
    with open(path) as fh:
        log = json.load(fh)
    df = pd.DataFrame(log['records'])
    fr = log['params']['fractions']
    x = np.arange(len(fr))
    plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 8.5, 'svg.fonttype': 'none',
                         'axes.edgecolor': INK2, 'axes.linewidth': .8, 'text.color': INK,
                         'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2})
    fig, axes = plt.subplots(2, 4, figsize=(14, 7.4), sharex=True, sharey='row',
                             gridspec_kw=dict(height_ratios=[1.45, 1], hspace=.12, wspace=.09))
    for j, (title, major, arms) in enumerate(PANELS):
        d = df[df.majority == major]
        none = d[d.arm == 'none'].pivot(index='fraction', columns='replicate', values='gmp_cor').loc[fr]
        top, bot = axes[:, j]
        for (lo, hi), name in ((REG, 'Reg-Arrest data'), (DIS, 'Dis-Arrest data')):
            top.axhspan(lo, hi, color='#f1f1f1', lw=0, zorder=0)
            top.text(-.38, hi - .5, name, fontsize=7.5, color=INK2, va='top')
        top.plot(x, none.mean(axis=1), color=INK2, lw=1.5, ls=(0, (4, 2.7)), zorder=2,
                 label='identical cells (control)')
        for k, (arm, lab, c, mk, ls) in enumerate(arms):
            a = d[(d.arm == arm) & d.fraction.isin(fr)]
            off = (k - (len(arms) - 1) / 2) * .09
            for ax, col in ((top, 'gmp_cor'), (bot, 'best_pc_auc')):
                m = a.groupby('fraction')[col].mean().loc[fr]
                ax.plot(x + off, m, color=c, lw=2, ls=ls, marker=mk, ms=6.5, mec='white', mew=1,
                        zorder=4, label=lab if ax is top else None)
                ax.scatter(a.fraction.map(dict(zip(fr, x))) + off, a[col], s=7, color=c, lw=0,
                           alpha=.75, zorder=5)
        null = d[d.fraction.isin(fr)].groupby('fraction').auc_null95.mean().loc[fr]
        bot.plot(x, null, color=INK2, lw=1.5, ls=(0, (4, 2.7)), zorder=2)
        if j == 0:
            bot.text(1.1, null.iloc[1] + .02, 'shuffled labels, 95%', fontsize=7.5, color=INK2)
        top.set_title(title, fontsize=10.5, loc='left', pad=22, fontweight='bold')
        top.text(0, 1.025, f'majority: {"coordinated" if major == "coordinated" else "weakly correlated"} cells',
                 transform=top.transAxes, fontsize=8.5, color=INK2)
        top.legend(fontsize=7.8, frameon=False, loc='upper left', bbox_to_anchor=(0, .995),
                   handlelength=2.6, labelspacing=.3)
        bot.set_xticks(x, [f'{100 * f:g}' for f in fr])
        bot.set_xlabel('minority (% of 1,000 cells)')
        for ax in (top, bot):
            ax.spines[['top', 'right']].set_visible(False)
            ax.grid(axis='y', color=GRID, lw=.6)
            ax.set_axisbelow(True)
            ax.tick_params(length=3)
            ax.set_xlim(-.45, len(fr) - .55)
    axes[0, 0].set_ylim(0, 72)
    axes[0, 0].set_yticks(range(0, 61, 10))
    axes[0, 0].set_ylabel('GMP-Cor of the mixture')
    axes[1, 0].set_ylim(.5, 1.02)
    axes[1, 0].set_ylabel('minority vs majority\n(AUC of the best of 10 PCs)')
    n = log['params']['n_replicates']
    fig.text(.125, .005, f'Exploratory simulation. Large markers: mean of {n} replicates; small dots: single '
             'replicates. One gene network and one set of gene means throughout.', fontsize=8, color=INK2)
    stem = os.path.join(_RES, 'figures', os.path.splitext(os.path.basename(path))[0])
    for ext in ('svg', 'png'):
        fig.savefig(f'{stem}.{ext}', dpi=200, bbox_inches='tight')
    print(stem)


if __name__ == '__main__':
    main()
