"""
Two 4 x 4 grids: effect of a rare and/or slightly different subpopulation on GMP-Cor
(Reviewer #3, comment 8). Follows the exploratory run in rare_subtle_subpopulation_run.py.

Columns  1, 5, 10, 25% of 1,000 cells belong to the subpopulation.
Rows     10, 25, 50, 100% of the genes differ in the subpopulation.
Grid A, different wiring      the chosen genes swap network positions within expression-rank bins
                              of 20. Gene means, module sizes and module strengths are unchanged.
Grid B, different expression  the expression ranking of the chosen genes is inverted, as in
                              Extended Data Fig. S6A (`invert_gene_means`); the network is shared.
                              At 100% this is exactly the Fig. S6A subpopulation.
The chosen gene sets are nested (10% within 25% within 50%) and spread evenly over expression rank.

Networks  Three, chosen on the pure majority population only: the first three seeds from 20 upwards
          whose mean GMP-Cor (3 count draws, chi = 0.7) lies in the range of the Reg-Arrest data,
          21.9-38.1. The network is a block: conditions are compared only within a network.
Effect    Paired difference from a control in which the same number of cells is replaced by new
          cells of the majority type. All conditions of a replicate share their random numbers.

Usage (rnaseq_correlations environment):
  python simulations/rare_subpopulation_grid_run.py [--reps 10] [--procs 12]
  python simulations/rare_subpopulation_grid_run.py --plot <log.json>
  python simulations/rare_subpopulation_grid_run.py --modes      (which cells carry GMP-Cor in grid B)
Outputs: results/simulation_results/{logs,raw,figures}/rare_subpopulation_grid_<timestamp>*
"""
import os
for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')
import sys
import json
import time
import argparse
import datetime
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.sparse.linalg import eigsh
from scipy.stats import t as t_dist

import rare_subtle_subpopulation_run as ex      # helpers of the exploratory run; sets sys.path
import src.analysis_functions as af
import src.simulations as s

_RES = ex._RES
CELLS = [0.01, 0.05, 0.10, 0.25]
GENES = [10, 25, 50, 100]
KINDS = {'wiring': 'Different wiring', 'expression': 'Different expression'}
SCREEN = {20: [33.3, 30.7, 33.0], 21: [33.5, 30.5, 32.6], 22: [54.7, 59.5, 56.7],
          23: [68.7, 59.3, 62.8], 24: [37.5, 44.6, 38.2], 25: [41.6, 41.2, 35.2],
          26: [19.5, 14.6, 21.8], 27: [32.8, 26.7, 28.8], 28: [19.0, 19.0, 19.5],
          29: [34.9, 31.4, 35.0], 30: [35.0, 39.2, 36.3], 31: [23.3, 26.1, 27.4]}
P = {k: ex.P[k] for k in ('n_cells', 'n_genes', 'pareto_shape', 'hub_probability', 'gene_mean_seed',
                          'inv_gamma_shape', 'inv_gamma_scale', 'dropout_rate', 'nb_r',
                          'cell_amplitude', 'gene_choice_seed', 'rank_bin', 'norm_sum', 'mvn',
                          'gmp_cor_definition')}
P.update(chi=0.7, network_seeds=[20, 21, 27], cell_fractions=CELLS, gene_percent=GENES,
         network_rule='first 3 seeds from 20 with mean pure GMP-Cor within 21.9-38.1',
         network_screen_gmp_cor=SCREEN, n_scrambles=10, scramble_seed='10000+rep',
         count_seeds='100000*network_index + 1000*rep (majority), +1 (minority, same for all conditions)',
         eigenvalues='empirical: eigvalsh of the Gram matrix; scrambled maximum: Lanczos (tol 1e-10)',
         pure_minority_replicates=3)


def gmp(x, rep):
    """GMP-Cor with the steps of af.get_eig_dist. Only the largest eigenvalue of each scramble is
    needed for the threshold, so it is computed by Lanczos instead of a full decomposition."""
    np.random.seed(10_000 + rep)
    x = x[:, (x > 0).any(axis=0)]
    x = x[(x > 0).any(axis=1)]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        z = af.z_transform(af.normalize(x, method='sum', target_sum=P['norm_sum']))
    n = len(z)
    top = []
    for _ in range(P['n_scrambles']):
        m = af.scramble(z)
        top.append(eigsh(m @ m.T / n, k=1, which='LA', tol=1e-10, v0=np.ones(n),
                         return_eigenvectors=False)[0])
    thr = np.mean(top)
    ev = np.linalg.eigvalsh(z @ z.T / n)
    return float((ev[ev > thr] - thr).sum())


def inverted_means(mu, pct):
    """Invert the expression ranking among pct% of the genes. 100% = s.invert_gene_means(mu)."""
    k = int(round(P['rank_bin'] * pct / 100))
    idx = np.sort(np.concatenate([b[:k] for b in ex.gene_order(mu)]))
    out = mu.copy()
    out[idx] = s.invert_gene_means(mu[idx])
    return out


_net = {}


def setup(seed):
    np.random.multivariate_normal = ex._mvn
    if seed not in _net:
        _net.clear()
        ex._chol.clear()
        _net[seed] = (s.draw_gene_means(P['n_genes'], seed=P['gene_mean_seed'],
                                        inv_gamma_shape=P['inv_gamma_shape'],
                                        inv_gamma_scale=P['inv_gamma_scale']),
                      s.generate_gram_hub_matrix(P['n_genes'], P['chi'], P['pareto_shape'],
                                                 P['hub_probability'], seed=seed))
    return _net[seed]


def task(a):
    """One network, one replicate, one kind of difference ('control' = replaced by majority cells)."""
    net, rep, kind = a
    mu, sig = setup(P['network_seeds'][net])
    n, seed, same = P['n_cells'], 100_000 * net + 1000 * rep, np.arange(P['n_genes'])
    nmax = int(max(CELLS) * n)
    base = dict(network=P['network_seeds'][net], replicate=rep, kind=kind)
    major = ex.population(sig, mu, same, n, seed)
    recs = []
    if kind == 'control':
        recs.append(dict(base, genes_pct=0, cells=0.0, gmp_cor=gmp(major, rep),
                         non_zero=float((major > 0).mean()),
                         genes_per_cell=float((major > 0).sum(1).mean())))
    for pct in ([0] if kind == 'control' else GENES):
        o = ex.rewire_map(mu, pct) if kind == 'wiring' else same
        m = inverted_means(mu, pct) if kind == 'expression' else mu
        minor = ex.population(sig, m, o, nmax, seed + 1)
        for f in CELLS:
            k = int(round(f * n))
            recs.append(dict(base, genes_pct=pct, cells=f,
                             gmp_cor=gmp(np.vstack([major[:n - k], minor[:k]]), rep),
                             genes_per_cell=float((minor > 0).sum(1).mean())))
        if kind != 'control' and rep < P['pure_minority_replicates']:
            recs.append(dict(base, genes_pct=pct, cells=1.0,
                             gmp_cor=gmp(ex.population(sig, m, o, n, seed + 1), rep)))
    return recs


def checks(net):
    """Fast GMP-Cor against the unmodified pipeline (src, full SVD), and the size of the changes."""
    import io
    import contextlib
    mu, sig = setup(P['network_seeds'][net])
    x = ex.population(sig, mu, np.arange(len(mu)), P['n_cells'], 100_000 * net)
    np.random.seed(10_000)
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter('ignore')
        ref = s.gmp_cor(x, norm_sum=P['norm_sum'])['gmp_cor']
    iu = np.triu_indices(len(mu), 1)
    st = s.generate_gram_hub_matrix(P['n_genes'], P['chi'], P['pareto_shape'], P['hub_probability'],
                                    seed=P['network_seeds'][net], return_structure=True)[1]
    out = dict(network=P['network_seeds'][net], gmp_cor_fast=gmp(x, 0), gmp_cor_pipeline=ref,
               largest_modules=sorted(map(int, st['sizes']))[::-1][:5],
               full_inversion_is_figS6=bool(np.array_equal(inverted_means(mu, 100),
                                                           s.invert_gene_means(mu))))
    for q in GENES:
        pos = np.argsort(ex.rewire_map(mu, q))
        out[f'network_correlation_rewired_{q}'] = float(
            np.corrcoef(sig[iu], sig[np.ix_(pos, pos)][iu])[0, 1])
        m = inverted_means(mu, q)
        out[f'spearman_means_inverted_{q}'] = float(s.scipy_stats.spearmanr(mu, m).statistic)
        out[f'median_fold_change_inverted_{q}'] = float(
            2 ** np.median(np.abs(np.log2(m[m != mu] / mu[m != mu]))))
    return out


def summarise(df):
    ctl = df[df.kind == 'control'].set_index(['network', 'replicate', 'cells']).gmp_cor
    d = df[(df.kind != 'control') & (df.cells < 1)].copy()
    d['control'] = ctl.reindex(pd.MultiIndex.from_frame(d[['network', 'replicate', 'cells']])).values
    d['delta'] = d.gmp_cor - d.control
    g = d.groupby(['kind', 'genes_pct', 'cells', 'network'], sort=False)
    net = g.agg(gmp=('gmp_cor', 'mean'), control=('control', 'mean'), control_sd=('control', 'std'),
                delta=('delta', 'mean'), delta_sd=('delta', 'std'), n=('delta', 'size')).reset_index()
    net['pct'] = 100 * net.delta / net.control
    half = t_dist.ppf(.975, net.n - 1) * net.delta_sd / np.sqrt(net.n)
    net['ci_low'], net['ci_high'] = net.delta - half, net.delta + half
    net['ci_excludes_0'] = net.ci_low * net.ci_high > 0
    net['exceeds_2sd'] = net.delta.abs() > 2 * net.control_sd
    tab = net.groupby(['kind', 'genes_pct', 'cells'], sort=False).agg(
        gmp=('gmp', 'mean'), control=('control', 'mean'), delta=('delta', 'mean'), pct=('pct', 'mean'),
        pct_min=('pct', 'min'), pct_max=('pct', 'max'), networks_ci=('ci_excludes_0', 'sum'),
        networks_2sd=('exceeds_2sd', 'sum')).reset_index()
    return net, tab


def mode_task(a):
    """Which cells carry GMP-Cor when the subpopulation has inverted expression? For every mode above
    the threshold: share of its cell weight in the subpopulation, and its effective cell number."""
    net, rep, pct = a
    mu, sig = setup(P['network_seeds'][net])
    n, seed, same = P['n_cells'], 100_000 * net + 1000 * rep, np.arange(P['n_genes'])
    major = ex.population(sig, mu, same, n, seed)
    minor = ex.population(sig, inverted_means(mu, pct), same, int(max(CELLS) * n), seed + 1)
    recs = []
    for f in CELLS:
        k = int(round(f * n))
        x, lab = np.vstack([major[:n - k], minor[:k]]), np.r_[np.zeros(n - k), np.ones(k)]
        x = x[:, (x > 0).any(axis=0)]
        keep = (x > 0).any(axis=1)
        x, lab = x[keep], lab[keep]
        z = af.z_transform(af.normalize(x, method='sum', target_sum=P['norm_sum']))
        ev, u = np.linalg.eigh(z @ z.T / len(z))
        total = gmp(x, rep)
        # threshold recovered from GMP-Cor itself: sum(max(ev - thr, 0)) decreases in thr
        lo, hi = 0.0, ev[-1]
        for _ in range(60):
            thr = (lo + hi) / 2
            lo, hi = (thr, hi) if np.maximum(ev - thr, 0).sum() > total else (lo, thr)
        up = ev > thr
        share, cells = (u[:, up] ** 2 * lab[:, None]).sum(0), 1 / (u[:, up] ** 4).sum(0)
        w, own = ev[up] - thr, share > .5
        recs.append(dict(network=P['network_seeds'][net], replicate=rep, genes_pct=pct, cells=f,
                         gmp_cor=total, from_subpopulation_modes=float(w[own].sum()),
                         from_other_modes=float(w[~own].sum()), n_subpopulation_modes=int(own.sum()),
                         cells_per_subpopulation_mode=float(np.median(cells[own])) if own.any() else None))
    return recs


def modes(reps, procs):
    tasks = [(n, r, q) for q in (50, 100) for r in range(reps) for n in range(len(P['network_seeds']))]
    with Pool(procs) as pool:
        df = pd.DataFrame([r for rs in pool.imap_unordered(mode_task, tasks, chunksize=1) for r in rs])
    df = df.sort_values(['genes_pct', 'cells', 'network', 'replicate'], ignore_index=True)
    tab = df.groupby(['genes_pct', 'cells']).mean(numeric_only=True).drop(columns=['network', 'replicate'])
    stem = 'rare_subpopulation_grid_modes_' + datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    with open(os.path.join(_RES, 'logs', stem + '.json'), 'w') as fh:
        json.dump(dict(params=dict(P, n_replicates=reps), records=json.loads(df.to_json(orient='records'))),
                  fh, indent=1)
    txt = ('INVERTED EXPRESSION: WHICH CELLS CARRY GMP-COR\nsubpopulation modes = modes above the threshold '
           f'with > 50% of their cell weight in the subpopulation\nmean of {reps} replicates x networks '
           f'{P["network_seeds"]}\n\n{tab.round(1).to_string()}\n\nparameters: {json.dumps(P)}\n')
    with open(os.path.join(_RES, 'raw', stem + '.txt'), 'w') as fh:
        fh.write(txt)
    print(txt.split('\nparameters')[0], stem)


def report(log, net, tab):
    p = log['params']
    out = ['SUBPOPULATION GRIDS: CHANGE OF GMP-COR', '',
           f'{p["n_replicates"]} count replicates x networks {p["network_seeds"]}, chi = {p["chi"]}, '
           f'{p["n_cells"]} cells, {p["n_genes"]} genes', '']
    out += [f'pure majority, network {k}: GMP-Cor {v["mean"]:.1f} +/- {v["sd"]:.1f} (range '
            f'{v["min"]:.1f}-{v["max"]:.1f}), non-zero {100 * v["non_zero"]:.1f}%'
            for k, v in log['pure_majority'].items()]
    for kind, name in KINDS.items():
        out += ['', f'{name.upper()}: mean change in % of the control [lowest, highest network]; mean '
                'GMP-Cor;', '  a = networks (of 3) whose 95% CI of the paired change excludes 0; '
                'b = networks where the change exceeds 2 SD of the control replicates',
                '  genes \\ cells ' + ''.join(f'{f"{100 * f:g}%":^38}' for f in CELLS)]
        for q in GENES:
            row = f'  {q:>4}%         '
            for f in CELLS:
                r = tab[(tab.kind == kind) & (tab.genes_pct == q) & (tab.cells == f)].iloc[0]
                txt = (f'{r.pct:+.1f} [{r.pct_min:+.1f},{r.pct_max:+.1f}]; {r.gmp:.1f}; '
                       f'a{r.networks_ci} b{r.networks_2sd}')
                row += f'{txt:^38}'
            out.append(row)
        out.append('  pure subpopulation (3 replicates), GMP-Cor by network: ' + '; '.join(
            f'{q}%: ' + ', '.join(f'{v:.1f}' for v in log['pure_minority'][kind][str(q)].values())
            for q in GENES))
    out += ['', 'checks:'] + [f'  {json.dumps(c)}' for c in log['checks']]
    out += ['', 'parameters: ' + json.dumps(p)]
    return '\n'.join(out) + '\n'


def plot(path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    with open(path) as fh:
        log = json.load(fh)
    net, tab = pd.DataFrame(log['by_network']), pd.DataFrame(log['summary'])
    ink, ink2 = '#191919', '#666666'
    cmap = LinearSegmentedColormap.from_list('d', ['#dc3c3d', '#f3a9a4', '#efefef', '#9dc8f7', '#257de0'])
    lim = np.log2(3)                    # colour = log2 fold change, so x2 and x1/2 are equally strong
    plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 9, 'svg.fonttype': 'none',
                         'text.color': ink, 'axes.labelcolor': ink, 'xtick.color': ink,
                         'ytick.color': ink})

    def grid(ax, t, second=True, size=11):
        m = np.log2(1 + t.pivot(index='genes_pct', columns='cells', values='pct').loc[GENES, CELLS] / 100)
        im = ax.imshow(m, cmap=cmap, vmin=-lim, vmax=lim, origin='lower', aspect='auto')
        for i, q in enumerate(GENES):
            for j, f in enumerate(CELLS):
                r = t[(t.genes_pct == q) & (t.cells == f)].iloc[0]
                c = 'white' if abs(np.log2(1 + r.pct / 100)) > .8 * lim else ink
                v = f'{r.pct:+.0f}%'.replace('-', '\u2212').replace('+0%', '0%').replace('\u22120%', '0%')
                ax.text(j, i + (.13 if second else 0), v, ha='center', va='center', color=c,
                        fontsize=size, fontweight='bold')
                if second:
                    ax.text(j, i - .2, f'{r.gmp:.1f}', ha='center', va='center', color=c, fontsize=8.5)
        ax.set_xticks(range(4), [f'{100 * f:g}' for f in CELLS])
        ax.set_yticks(range(4), GENES)
        ax.set_xticks(np.arange(.5, 3), minor=True)
        ax.set_yticks(np.arange(.5, 3), minor=True)
        ax.grid(which='minor', color='white', lw=2)
        ax.tick_params(which='both', length=0)
        ax.spines[:].set_visible(False)
        return im

    def bar(fig, im, axes, **kw):
        v = [-60, -40, -20, 0, 50, 100, 200]
        cb = fig.colorbar(im, ax=axes, label='change in GMP-Cor vs control', **kw)
        cb.set_ticks([np.log2(1 + x / 100) for x in v],
                     labels=[f'{x:+d}%'.replace('-', '\u2212').replace('+0', '0') for x in v])
        cb.outline.set_visible(False)

    ylab = {'wiring': 'rewired genes (%)', 'expression': 'genes with inverted\nexpression ranking (%)'}
    stem = os.path.join(_RES, 'figures', os.path.splitext(os.path.basename(path))[0])
    fig, axes = plt.subplots(1, 2, figsize=(9.8, 4.3), layout='constrained')
    for ax, (k, name), letter in zip(axes, KINDS.items(), 'AB'):
        im = grid(ax, tab[tab.kind == k])
        ax.set_title(f'{letter}  {name}', loc='left', fontweight='bold', fontsize=11)
        ax.set_xlabel('subpopulation (% of cells)')
        ax.set_ylabel(ylab[k])
    bar(fig, im, axes, shrink=.85, aspect=25)
    fig.supxlabel(f'Bold: change relative to the control. Below: GMP-Cor of the mixture (control '
                  f'{tab.control.mean():.1f}). Mean of {len(log["params"]["network_seeds"])} networks, '
                  f'{log["params"]["n_replicates"]} replicates each.', fontsize=8, color=ink2)
    for e in ('svg', 'png'):
        fig.savefig(f'{stem}.{e}', dpi=200)

    seeds = log['params']['network_seeds']
    fig, axes = plt.subplots(2, len(seeds), figsize=(10.5, 6.4), layout='constrained', sharex=True,
                             sharey=True)
    for i, (k, name) in enumerate(KINDS.items()):
        for j, sd in enumerate(seeds):
            im = grid(axes[i, j], net[(net.kind == k) & (net.network == sd)], second=False, size=10)
            axes[i, j].set_title(f'{name}, network {sd}', loc='left', fontsize=9.5)
        axes[i, 0].set_ylabel(ylab[k])
    for ax in axes[1]:
        ax.set_xlabel('subpopulation (% of cells)')
    bar(fig, im, axes, shrink=.7, aspect=30)
    for e in ('svg', 'png'):
        fig.savefig(f'{stem}_by_network.{e}', dpi=200)
    print(stem)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--reps', type=int, default=10)
    ap.add_argument('--procs', type=int, default=12)
    ap.add_argument('--plot')
    ap.add_argument('--modes', action='store_true', help='which cells carry GMP-Cor (grid B)')
    a = ap.parse_args()
    if a.plot:
        return plot(a.plot)
    if a.modes:
        return modes(a.reps, a.procs)
    t0 = time.time()
    nets = range(len(P['network_seeds']))
    tasks = [(n, r, k) for k in ('wiring', 'expression', 'control') for r in range(a.reps) for n in nets]
    with Pool(a.procs) as pool:
        chk = pool.map_async(checks, nets, chunksize=1)
        recs = [r for rs in pool.imap_unordered(task, tasks, chunksize=1) for r in rs]
        chk = chk.get()
    df = pd.DataFrame(recs).sort_values(['kind', 'genes_pct', 'cells', 'network', 'replicate'],
                                        ignore_index=True)
    net, tab = summarise(df)
    pure = df[(df.kind == 'control') & (df.cells == 0)].groupby('network')
    minor = df[df.cells == 1].groupby(['kind', 'genes_pct', 'network']).gmp_cor.mean()
    stem = 'rare_subpopulation_grid_' + datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    log = dict(params=dict(P, n_replicates=a.reps, processes=a.procs), checks=chk,
               runtime_s=round(time.time() - t0, 1),
               pure_majority={str(k): dict(mean=float(g.gmp_cor.mean()), sd=float(g.gmp_cor.std()),
                                           min=float(g.gmp_cor.min()), max=float(g.gmp_cor.max()),
                                           non_zero=float(g.non_zero.mean())) for k, g in pure},
               pure_minority={k: {str(q): {str(n): float(minor[k, q, n]) for n in P['network_seeds']}
                                  for q in GENES} for k in KINDS},
               summary=json.loads(tab.to_json(orient='records')),
               by_network=json.loads(net.to_json(orient='records')),
               records=json.loads(df.to_json(orient='records')))
    path = os.path.join(_RES, 'logs', stem + '.json')
    with open(path, 'w') as fh:
        json.dump(log, fh, indent=1)
    df.to_csv(os.path.join(_RES, 'raw', stem + '.csv'), index=False)
    txt = report(log, net, tab)
    with open(os.path.join(_RES, 'raw', stem + '.txt'), 'w') as fh:
        fh.write(txt)
    print(txt.split('\nparameters')[0])
    plot(path)
    print(f'{time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
