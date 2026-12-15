"""UMI-per-cell (with and without tmRNA) and genes-detected-per-cell violin plots for the 15 samples reported in the manuscript.

Input : data_for_paper/*.csv  (full cell x gene matrices, used as-is:
        no cell or gene filtering, no normalisation; 16s, tmRNA, reporters kept)
Sample set: every matrix in data_for_paper minus TO_EXCLUDE (same list as figure3.py).
Groups: 'category' column of results/data_metrics/data_metrics.csv
        (r = Reg-Arrest / regulated, d = Dis-Arrest).
Outputs (results/per_cell_distributions/):
        umi_per_cell_violin.svg, umi_per_cell_violin_preview.png,
        genes_per_cell_violin.svg, genes_per_cell_violin_preview.png,
        umi_per_cell_summary.csv (per-sample n_cells, n_genes, UMI quantiles),
        genes_per_cell_summary.csv (per-sample genes-detected quantiles),
        umi_per_cell_no_tmRNA_violin.svg, umi_per_cell_no_tmRNA_violin_preview.png,
        umi_per_cell_no_tmRNA_summary.csv (UMI quantiles after removing the tmRNA column,
        plus tmRNA's share of each sample's total counts)
tmRNA removal: only the exact column 'tmRNA' is dropped, for the no-tmRNA plot only;
present in sample_2b/13a/13b/15a/15b, absent from the other 10 matrices (unchanged).
Genes detected per cell = number of genes with count > 0 in that cell.
All plots use the same sample order (by group, then median UMI/cell).

Can be run from any directory.
"""
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

root_dir = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
data_dir = os.path.join(root_dir, 'data_for_paper')
out_dir = os.path.join(root_dir, 'results', 'per_cell_distributions')
os.makedirs(out_dir, exist_ok=True)

TO_EXCLUDE = ['adam_matrix_filtered.csv', 'deb_Ec_CDS_untreated.csv', 'deb_KP_CDS_untreated.csv']
REG_COLOR = 'steelblue'
DIS_COLOR = '#E07B54'
GROUP_NAME = {'r': 'Regulated', 'd': 'Dis-Arrest'}
fsize = 10

metrics = pd.read_csv(os.path.join(root_dir, 'results', 'data_metrics', 'data_metrics.csv'), index_col=0)
category = dict(zip(metrics['file_name'], metrics['category']))

files = sorted(f for f in os.listdir(data_dir) if f.endswith('.csv') and f not in TO_EXCLUDE)
assert len(files) == 15, files

umis, genes, umis_nt, rows, grows, trows = {}, {}, {}, [], [], []
for f in files:
    m = pd.read_csv(os.path.join(data_dir, f), index_col=0)
    u = m.sum(axis=1).to_numpy(dtype=float)  # total UMIs per cell, all genes
    umis[f] = u
    has_tm = 'tmRNA' in m.columns
    u_nt = m.drop(columns='tmRNA').sum(axis=1).to_numpy(dtype=float) if has_tm else u.copy()
    umis_nt[f] = u_nt
    tq = np.percentile(u_nt, [0, 25, 50, 75, 100])
    trows.append(dict(file_name=f, category=category[f], n_cells=m.shape[0], has_tmRNA=has_tm,
                      tmRNA_frac_of_counts=(1 - u_nt.sum() / u.sum()),
                      min=tq[0], q25=tq[1], median=tq[2], q75=tq[3], max=tq[4], mean=u_nt.mean(),
                      n_zero_umi_cells=int((u_nt == 0).sum())))
    g = (m.to_numpy() > 0).sum(axis=1).astype(float)  # genes detected per cell
    genes[f] = g
    gq = np.percentile(g, [0, 25, 50, 75, 100])
    grows.append(dict(file_name=f, category=category[f], n_cells=m.shape[0], n_genes=m.shape[1],
                      min=gq[0], q25=gq[1], median=gq[2], q75=gq[3], max=gq[4], mean=g.mean()))
    q = np.percentile(u, [0, 25, 50, 75, 100])
    rows.append(dict(file_name=f, category=category[f], n_cells=m.shape[0], n_genes=m.shape[1],
                     min=q[0], q25=q[1], median=q[2], q75=q[3], max=q[4], mean=u.mean(),
                     n_zero_umi_cells=int((u == 0).sum())))
summary = pd.DataFrame(rows)

# order: regulated group first, then dis-arrest; within group by median UMI
summary['grp_order'] = summary['category'].map({'r': 0, 'd': 1})
summary = summary.sort_values(['grp_order', 'median'], ascending=[True, False]).drop(columns='grp_order')
try:
    summary.to_csv(os.path.join(out_dir, 'umi_per_cell_summary.csv'), index=False)
except PermissionError:
    print('WARNING: umi_per_cell_summary.csv is locked (open elsewhere?); not rewritten')

order = summary['file_name'].tolist()
labels = [f.replace('.csv', '').replace('_filtered', '') for f in order]
colors = [REG_COLOR if category[f] == 'r' else DIS_COLOR for f in order]
from matplotlib.patches import Patch


def violin_figure(values, ylabel, stem):
    # log10 for the violin density; zero values (if any) cannot be log-plotted
    data = [np.log10(values[f][values[f] > 0]) for f in order]
    fig, ax = plt.subplots(figsize=(10, 4.2))
    pos = np.arange(1, len(order) + 1)
    vp = ax.violinplot(data, positions=pos, widths=0.8, showextrema=False)
    for body, c in zip(vp['bodies'], colors):
        body.set_facecolor(c)
        body.set_edgecolor('white')
        body.set_linewidth(1)
        body.set_alpha(0.85)
    n_zero = [int((values[f] == 0).sum()) for f in order]
    for x, d, nz in zip(pos, data, n_zero):
        if nz:  # zero-count cells are omitted from the log-scale violin; say so
            ax.text(x, 0.02, f'+{nz} cells\nat 0', transform=ax.get_xaxis_transform(),
                    ha='center', va='bottom', fontsize=fsize - 3, color='0.3')
        q1, med, q3 = np.percentile(d, [25, 50, 75])  # dot = median, bar = IQR
        ax.vlines(x, q1, q3, color='k', lw=2)
        ax.scatter(x, med, s=14, color='white', edgecolor='k', zorder=3, lw=0.8)
        # n = plotted (non-zero) cells
        ax.text(x, 1.01, f'n={len(d)}', transform=ax.get_xaxis_transform(), ha='center',
                va='bottom', fontsize=fsize - 3, color='0.3')
    ax.set_xticks(pos)
    ax.set_xticklabels(labels, rotation=45, ha='right', fontsize=fsize - 2)
    ymin, ymax = np.floor(min(d.min() for d in data)), np.ceil(max(d.max() for d in data))
    ticks = np.arange(ymin, ymax + 1)
    ax.set_yticks(ticks)
    ax.set_yticklabels([f'$10^{{{int(t)}}}$' for t in ticks], fontsize=fsize - 2)
    ax.set_ylabel(ylabel, fontsize=fsize)
    ax.spines[['top', 'right']].set_visible(False)
    ax.grid(axis='y', color='0.9', lw=0.6)
    ax.set_axisbelow(True)
    ax.set_xlim(0.4, len(order) + 0.6)
    ax.legend(handles=[Patch(color=REG_COLOR, label=GROUP_NAME['r']),
                       Patch(color=DIS_COLOR, label=GROUP_NAME['d'])],
              frameon=False, fontsize=fsize - 2, loc='upper right', bbox_to_anchor=(1, 0.98))
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, f'{stem}.svg'))
    fig.savefig(os.path.join(out_dir, f'{stem}_preview.png'), dpi=200)


violin_figure(umis, 'UMIs per cell', 'umi_per_cell_violin')
violin_figure(genes, 'Genes detected per cell', 'genes_per_cell_violin')
violin_figure(umis_nt, 'UMIs per cell (tmRNA removed)', 'umi_per_cell_no_tmRNA_violin')

tsummary = pd.DataFrame(trows).set_index('file_name').loc[order].reset_index()
tsummary.to_csv(os.path.join(out_dir, 'umi_per_cell_no_tmRNA_summary.csv'), index=False)
print(tsummary.to_string(index=False))

gsummary = pd.DataFrame(grows).set_index('file_name').loc[order].reset_index()
gsummary.to_csv(os.path.join(out_dir, 'genes_per_cell_summary.csv'), index=False)
print(gsummary.to_string(index=False))
print(summary.to_string(index=False))
