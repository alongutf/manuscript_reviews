"""
Supplementary figure (new, number to be assigned) — GMP-Cor per cluster of Figure 1H.
Reviewer 5, comment 2.3. Same layout as the Dis-Arrest-only cluster figure of the
first revision (scripts/dis_arrest_cluster_figure.py).

  A  UMAP coloured by Leiden cluster, with the GMP-Cor of each cluster
     (median over the cell draws of the run)
  B  The same UMAP coloured by condition
  C  Share of Reg-Arrest and Dis-Arrest cells in each cluster

Cells, coordinates, cluster numbers and colours are those of Figure 1G-H.
sample_2b (batch 'exp') is excluded from the plot and from GMP-Cor; the UMAP and the
clusters themselves were computed with it.

GMP-Cor values are read from the run RUN, made with
  python scripts/cluster_gmp_cor_fig1h.py --exclude-2b --clusters-only --n 800 --draws 10 --jobs 12

Outputs (next to this script): figure_s_clusters.pdf, figure_s_clusters_preview.png
Can be run from any directory.
"""
import json
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(os.path.dirname(_HERE))
sys.path.insert(0, os.path.join(_REPO, 'scripts', 'figures'))

import pandas as pd
import matplotlib
matplotlib.use('Agg')
from figure_functions import PanelFigure

fsize = 10
RUN = 'cluster_gmp_cor_fig1h_no2b_clusters_20261222_164403'
CLUSTER_COLOR = {0: '#8073ac', 1: '#b2182b', 2: '#d6604d'}              # Figure 1H
CONDITION = {'dis1': 'Dis-Arrest', 'dis2': 'Dis-Arrest', 'reg1': 'Reg-Arrest', 'reg2': 'Reg-Arrest'}
CONDITION_COLOR = {'Reg-Arrest': '#a6dba0', 'Dis-Arrest': '#d6604d'}    # Figure 1G


def load():
    with open(os.path.join(_REPO, 'results', 'cluster_gmp_cor', RUN + '.json')) as fh:
        run = json.load(fh)
    assert run['params']['exclude_2b'] and run['excluded_batches'] == ['exp (sample_2b)']
    cells = pd.read_csv(os.path.join(_REPO, 'scanpy', os.path.basename(run['umap'])), index_col=0)
    cells = cells[cells['batch'] != 'exp'].copy()
    cells['condition'] = cells['batch'].map(CONDITION)
    assert cells['condition'].notna().all()
    gmp = {int(s['group'].split()[1].rstrip(':')): s for s in run['summary']}
    for c, s in gmp.items():
        assert s['pool'] == (cells['cluster'] == c).sum(), c     # plotted cells = analysed cells
    return cells, gmp


def umap_panel(ax, cells, key, colors, labels, title):
    # one scatter in random order, so that no group is drawn on top of another
    c = cells.sample(frac=1, random_state=0)
    ax.scatter(c.UMAP_1, c.UMAP_2, c=c[key].map(colors), s=1.6, alpha=.8, linewidths=0, rasterized=True)
    for k, label in labels.items():
        ax.scatter([], [], color=colors[k], s=28, linewidths=0, label=label)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(title, fontsize=fsize, pad=4)
    ax.legend(fontsize=fsize - 1, frameon=False, loc='upper center', bbox_to_anchor=(0.5, 0.0),
              ncol=len(labels), handletextpad=0.2, columnspacing=1.0, borderpad=0.1)


def panel_A(ax, cells, gmp):
    umap_panel(ax, cells, 'cluster', CLUSTER_COLOR, {c: f'cluster {c}' for c in gmp}, 'Leiden clusters')
    for c, s in gmp.items():
        x, y = cells.loc[cells['cluster'] == c, ['UMAP_1', 'UMAP_2']].median()
        ax.text(x, y, f"cluster {c}\nGMP-Cor = {s['gmp_median']:.1f}", fontsize=fsize - 2,
                ha='center', va='center', zorder=3,
                bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.8, linewidth=1,
                          edgecolor=CLUSTER_COLOR[c]))


def panel_B(ax, cells):
    umap_panel(ax, cells, 'condition', CONDITION_COLOR, {c: c for c in CONDITION_COLOR}, 'Condition')


def panel_C(ax, cells):
    n = pd.crosstab(cells['cluster'], cells['condition'])
    pct = 100 * n.div(n.sum(axis=1), axis=0)
    bottom = pd.Series(0.0, index=pct.index)
    for cond, color in CONDITION_COLOR.items():
        ax.bar(pct.index, pct[cond], bottom=bottom, width=0.7, color=color, edgecolor='white',
               linewidth=1, label=cond)
        for c in pct.index:
            if pct.loc[c, cond] > 6:         # smaller segments are too thin for a label
                ax.text(c, bottom[c] + pct.loc[c, cond] / 2, f'{pct.loc[c, cond]:.0f}%',
                        ha='center', va='center', fontsize=fsize - 2)
        bottom += pct[cond]
    for c in pct.index:
        ax.text(c, 102, f'{n.loc[c].sum():,}', ha='center', va='bottom', fontsize=fsize - 2)
    ax.set_xticks(list(pct.index))
    ax.set_xticklabels([str(c) for c in pct.index], fontsize=fsize - 1)
    ax.set_xlabel('Cluster', fontsize=fsize - 1)
    ax.set_ylabel('Cells in cluster (%)', fontsize=fsize - 1, labelpad=1)
    ax.set_ylim(0, 100)
    ax.tick_params(axis='y', labelsize=fsize - 2)
    ax.spines[['top', 'right']].set_visible(False)
    ax.set_title('Cluster composition', fontsize=fsize, pad=18)


if __name__ == '__main__':
    cells, gmp = load()
    pf = PanelFigure(figsize=(10, 3.8), label_offset=(-0.01, 0.07))
    panel_A(pf.add_panel([0.015, 0.10, 0.345, 0.80], label='A'), cells, gmp)
    panel_B(pf.add_panel([0.385, 0.10, 0.345, 0.80], label='B'), cells)
    ax_c = pf.add_panel([0.80, 0.16, 0.19, 0.67], label=' ')
    pf.fig.text(0.745, 0.97, 'C', **pf.label_style)      # level with A and B
    panel_C(ax_c, cells)
    pf.save(os.path.join(_HERE, 'figure_s_clusters.pdf'), dpi=600)
    pf.fig.savefig(os.path.join(_HERE, 'figure_s_clusters_preview.png'), dpi=250)
    print(pd.crosstab(cells['cluster'], cells['condition'], margins=True).to_string())
    for c, s in gmp.items():
        print(f"cluster {c}: GMP-Cor median {s['gmp_median']:.2f} ({s['gmp_min']:.2f}-{s['gmp_max']:.2f}), "
              f"{s['pool']} cells, {s['pct_dis']:.1f}% Dis-Arrest, median counts {s['med_counts']:.0f}")
