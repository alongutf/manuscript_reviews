"""
Rare and slightly different subpopulations (Reviewer #3, comment 8; also 6 and 7).
EXPLORATORY: 3 count replicates per condition, one gene network.

A minority (0.2-50% of 1,000 cells) is planted in a majority population. The minority differs
from the majority in one of these ways:
  rewire q     q% of the genes swap network positions (same gene means, same module sizes and
               strengths; genes swapped within expression-rank bins of 20)
  expr d xFC   d% of the genes have FC-fold different means, half up and half down (same network)
               and all means are rescaled to the same total, so depth does not differ
  both         rewire + expr
  wiring lost / gained   same genes and means, but the minority is weakly / strongly correlated
Two majorities are used: coordinated (chi = 0.7, Reg-Arrest-like GMP-Cor) and weakly
correlated (chi = 0.1, Dis-Arrest-like GMP-Cor).

What is held fixed
  * ONE network seed: the Pareto module sizes, the module strengths and the hubs are identical in
    every condition and replicate. ONE set of gene means. Replicates differ only in the cells drawn.
  * Within a replicate all conditions use the same random numbers (majority cells, minority latent
    draws, depths, dropout, scrambles). The effect of a subpopulation is therefore the paired
    difference from the 'none' arm, in which the same number of cells is replaced by new cells of
    the majority type.
  * Every matrix has 1,000 cells and 2,000 genes.

Usage (rnaseq_correlations environment):
  python simulations/rare_subtle_subpopulation_run.py [--reps 3] [--procs 12]
Outputs: results/simulation_results/{logs/*.json, raw/*.csv, raw/*.txt}, stem
rare_subtle_subpopulation_<timestamp>. The figure is drawn by rare_subtle_subpopulation_plot.py.
"""
import os
for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')
import sys
import json
import time
import argparse
import datetime
import io
import contextlib
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.linalg import eigh
from scipy.stats import rankdata

_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, _REPO)
import src.analysis_functions as af  # noqa: E402
import src.simulations as s  # noqa: E402

_RES = os.path.join(_REPO, 'results', 'simulation_results')

P = dict(
    n_cells=1000, n_genes=2000,
    network_seed=20,            # as in subpopulation_mixing / inverted_subpopulation_mixing
    pareto_shape=1.5, hub_probability=0.2,
    chi_coordinated=0.7, chi_weak=0.1,
    gene_mean_seed=7, inv_gamma_shape=1.5, inv_gamma_scale=0.03,
    dropout_rate=1.0, nb_r=0.5, cell_amplitude='lognormal(0.5, 1)',
    gene_choice_seed=0, rank_bin=20,
    count_seeds='majority 1000*rep, minority 1000*rep+1 (the same for every arm)',
    scramble_seed='10000+rep', n_scrambles=10, norm_sum=100,
    n_top_pcs=10, n_label_permutations=200,
    fractions=[0.002, 0.01, 0.05, 0.10, 0.25, 0.50],
    mvn='Cholesky', eigenvalues='eigvalsh of the cell-cell Gram matrix (same values as the SVD)',
    gmp_cor_definition='sum(max(lambda_i - max_scrambled_lambda, 0))',
)

# majority, arm, minority: chi, % genes rewired, % genes with changed mean, fold change
ARMS = [
    ('coordinated', 'none',               'hi', 0,   0,  1),
    ('coordinated', 'rewire 10%',         'hi', 10,  0,  1),
    ('coordinated', 'rewire 25%',         'hi', 25,  0,  1),
    ('coordinated', 'rewire 50%',         'hi', 50,  0,  1),
    ('coordinated', 'rewire 100%',        'hi', 100, 0,  1),
    ('coordinated', 'expr 10% x2',        'hi', 0,   10, 2),
    ('coordinated', 'expr 10% x8',        'hi', 0,   10, 8),
    ('coordinated', 'expr 50% x2',        'hi', 0,   50, 2),
    ('coordinated', 'expr 50% x8',        'hi', 0,   50, 8),
    ('coordinated', 'rewire 25% + expr 10% x2',  'hi', 25,  10, 2),
    ('coordinated', 'rewire 100% + expr 50% x8', 'hi', 100, 50, 8),
    ('coordinated', 'wiring lost',        'lo', 0,   0,  1),
    ('weak',        'none',               'lo', 0,   0,  1),
    ('weak',        'wiring gained',      'hi', 0,   0,  1),
    ('weak',        'expr 10% x8',        'lo', 0,   10, 8),
    ('weak',        'expr 50% x2',        'lo', 0,   50, 2),
    ('weak',        'expr 50% x8',        'lo', 0,   50, 8),
    ('weak',        'wiring gained + expr 50% x8', 'hi', 0, 50, 8),
]

_chol = {}
_cache = {}


def _mvn(mean, cov, size):
    if id(cov) not in _chol:
        _chol[id(cov)] = np.linalg.cholesky(cov + 1e-9 * np.eye(len(cov)))
    return np.random.standard_normal((size, len(cov))) @ _chol[id(cov)].T


def _fast_pcs(m):
    """af.get_pcs without the singular vectors: eigenvalues of m m^T / n, padded to p."""
    n, p = m.shape
    out = np.zeros(p)
    k = min(n, p)
    out[:k] = np.linalg.eigvalsh(m @ m.T / n)[::-1][:k]
    return out


def gene_order(mu):
    """Genes in expression-rank bins, shuffled within each bin. Taking the first k genes of every
    bin gives nested gene sets that are balanced over expression level."""
    rng = np.random.default_rng(P['gene_choice_seed'])
    r = np.argsort(mu)
    return np.array([rng.permutation(r[i:i + P['rank_bin']])
                     for i in range(0, len(mu), P['rank_bin'])])


def rewire_map(mu, pct):
    """o[i] = gene that takes network position i. Chosen genes are cycled within their bin, so
    every chosen gene moves."""
    o = np.arange(len(mu))
    k = int(round(P['rank_bin'] * pct / 100))
    if k > 1:
        for b in gene_order(mu):
            o[b[:k]] = np.roll(b[:k], 1)
    return o


def shifted_means(mu, pct, fc):
    m = mu.copy()
    k = int(round(P['rank_bin'] * pct / 100))
    for b in gene_order(mu):
        m[b[:k:2]] *= fc
        m[b[1:k:2]] /= fc
    return m * mu.sum() / m.sum()       # same total mRNA, so the minority does not differ in depth


def population(sigma, mu, o, n, seed):
    x = s.simulate_scRNA_data(n_cells=n, n_genes=len(mu), sigma=sigma, seed=seed,
                              dropout_rate=P['dropout_rate'], gene_mu=mu[o])[1]
    y = np.empty_like(x)
    y[:, o] = x
    return y


def gmp(x, rep):
    np.random.seed(10_000 + rep)
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return s.gmp_cor(x, norm_sum=P['norm_sum'])


def separation(x, lab):
    """Unsupervised separability: best AUC (minority vs majority) over the leading principal
    components, with the 95th percentile of the same statistic for shuffled labels."""
    x = x[:, (x > 0).any(axis=0)]
    keep = (x > 0).any(axis=1)
    x, lab = x[keep], lab[keep]
    n, k = len(x), P['n_top_pcs']
    n1 = int(lab.sum())
    if n1 == 0:
        return dict(best_pc_auc=np.nan, auc_null95=np.nan, best_pc=-1, top_mode_cells=np.nan)
    z = s._preprocess(x, norm_sum=P['norm_sum'])
    u = eigh(z @ z.T / n, subset_by_index=[n - k, n - 1])[1][:, ::-1]
    r = np.apply_along_axis(rankdata, 0, u)

    def auc(l):
        a = (l @ r - n1 * (n1 + 1) / 2) / (n1 * (n - n1))
        return np.maximum(a, 1 - a)
    obs = auc(lab.astype(float))
    rng = np.random.default_rng(0)
    null = [auc(rng.permutation(lab).astype(float)).max() for _ in range(P['n_label_permutations'])]
    return dict(best_pc_auc=float(obs.max()), auc_null95=float(np.percentile(null, 95)),
                best_pc=int(obs.argmax()) + 1, top_mode_cells=float(1 / np.sum(u[:, 0] ** 4)))


def _setup():
    np.random.multivariate_normal = _mvn
    af.get_pcs = _fast_pcs
    if _cache:                          # built once per process
        return _cache['mu'], _cache['sig']
    mu = s.draw_gene_means(P['n_genes'], seed=P['gene_mean_seed'],
                           inv_gamma_shape=P['inv_gamma_shape'], inv_gamma_scale=P['inv_gamma_scale'])
    sig = {k: s.generate_gram_hub_matrix(P['n_genes'], P[c], P['pareto_shape'],
                                         P['hub_probability'], seed=P['network_seed'])
           for k, c in (('hi', 'chi_coordinated'), ('lo', 'chi_weak'))}
    _cache.update(mu=mu, sig=sig)
    return mu, sig


def one_arm(task):
    """All minority fractions of one arm in one replicate."""
    rep, (major, arm, chi, q, d, fc) = task
    mu, sig = _setup()
    n = P['n_cells']
    a = population(sig['hi' if major == 'coordinated' else 'lo'], mu, np.arange(len(mu)), n, 1000 * rep)
    b = population(sig[chi], shifted_means(mu, d, fc), rewire_map(mu, q), n, 1000 * rep + 1)
    depth = dict(majority_genes_per_cell=float((a > 0).sum(1).mean()),
                 minority_genes_per_cell=float((b > 0).sum(1).mean()))
    recs = []
    for f in ([0.0] if arm == 'none' else []) + P['fractions'] + [1.0]:
        nb = int(round(f * n))
        x = np.vstack([a[:n - nb], b[:nb]])
        lab = np.r_[np.zeros(n - nb, int), np.ones(nb, int)]
        rec = dict(majority=major, arm=arm, rewired_pct=q, expr_pct=d, fold_change=fc, replicate=rep,
                   fraction=f, n_minority=nb, **depth, **gmp(x, rep))
        if 0 < f < 1:
            rec.update(separation(x, lab))
        recs.append(rec)
    return recs


def network_checks():
    """How different the rewired networks really are, and the modules of the fixed network."""
    mu, sig = _setup()
    r = sig['hi']
    st = s.generate_gram_hub_matrix(P['n_genes'], P['chi_coordinated'], P['pareto_shape'],
                                    P['hub_probability'], seed=P['network_seed'],
                                    return_structure=True)[1]
    lab, iu = st['labels'], np.triu_indices(len(mu), 1)
    out = dict(n_modules=len(st['sizes']), largest_modules=sorted(map(int, st['sizes']))[::-1][:6])
    for q in (10, 25, 50, 100):
        pos = np.argsort(rewire_map(mu, q))
        rb = r[np.ix_(pos, pos)]
        same = lab[iu[0]] == lab[iu[1]]
        kept = lab[pos][iu[0]] == lab[pos][iu[1]]
        out[f'rewire {q}%'] = dict(
            genes_in_a_different_module=float((lab[pos] != lab).mean()),
            within_module_pairs_kept=float((same & kept).sum() / same.sum()),
            network_correlation=float(np.corrcoef(r[iu], rb[iu])[0, 1]))
    return out


def eigenvalue_check():
    """GMP-Cor with the fast eigenvalue routine against the original SVD routine."""
    original = af.get_pcs
    mu, sig = _setup()
    x = population(sig['hi'], mu, np.arange(len(mu)), P['n_cells'], 0)
    fast = gmp(x, 0)['gmp_cor']
    af.get_pcs = original
    return dict(gmp_cor_fast=fast, gmp_cor_original_svd=gmp(x, 0)['gmp_cor'])


def summarise(df):
    """Paired difference from the 'none' arm at the same fraction and replicate."""
    key = ['majority', 'fraction', 'replicate']
    ref = df[df.arm == 'none'].set_index(key).gmp_cor
    df['delta_vs_none'] = df.gmp_cor - ref.reindex(pd.MultiIndex.from_frame(df[key])).values
    g = df.groupby(['majority', 'arm', 'fraction'], sort=False)
    t = g.agg(gmp_mean=('gmp_cor', 'mean'), gmp_sd=('gmp_cor', 'std'),
              delta_mean=('delta_vs_none', 'mean'), delta_min=('delta_vs_none', 'min'),
              delta_max=('delta_vs_none', 'max'), modes=('n_modes_above_threshold', 'mean'),
              nonzero=('fraction_non_zero', 'mean'), auc=('best_pc_auc', 'mean'),
              auc_null95=('auc_null95', 'mean')).reset_index()
    t['same_sign'] = (np.sign(t.delta_min) == np.sign(t.delta_max)) & (t.delta_min != 0)
    return t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--reps', type=int, default=3)
    ap.add_argument('--procs', type=int, default=12)
    args = ap.parse_args()
    t0 = time.time()
    tasks = [(r, arm) for r in range(args.reps) for arm in ARMS]
    with Pool(args.procs) as pool:
        checks = pool.apply_async(network_checks)
        eig = pool.apply_async(eigenvalue_check)
        recs = [r for rs in pool.imap_unordered(one_arm, tasks, chunksize=1) for r in rs]
        checks, eig = checks.get(), eig.get()
    order = {(m, a): i for i, (m, a, *_) in enumerate(ARMS)}
    df = pd.DataFrame(recs)
    df['_o'] = [order[k] for k in zip(df.majority, df.arm)]
    df = df.sort_values(['_o', 'fraction', 'replicate']).drop(columns='_o').reset_index(drop=True)
    tab = summarise(df)

    stem = 'rare_subtle_subpopulation_' + datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    log = dict(status='EXPLORATORY', params=dict(P, n_replicates=args.reps, processes=args.procs),
               arms=[dict(zip(('majority', 'arm', 'minority_chi', 'rewired_pct', 'expr_pct',
                               'fold_change'), a)) for a in ARMS],
               network_checks=checks, eigenvalue_check=eig, runtime_s=round(time.time() - t0, 1),
               summary=tab.to_dict('records'), records=df.to_dict('records'))
    with open(os.path.join(_RES, 'logs', stem + '.json'), 'w') as fh:
        json.dump(log, fh, indent=1)
    df.to_csv(os.path.join(_RES, 'raw', stem + '.csv'), index=False)

    out = ['RARE AND SLIGHTLY DIFFERENT SUBPOPULATIONS (exploratory)', '',
           f'{args.reps} count replicates per condition; one network (seed {P["network_seed"]}) and one '
           'set of gene means throughout.',
           "delta = paired difference from the 'none' arm (same number of cells replaced by majority-type "
           'cells): mean [min, max]. * = same sign in all replicates.', '',
           f'network: {json.dumps(checks)}', f'eigenvalue routine check: {json.dumps(eig)}', '']
    for (m, a), sub in tab.groupby(['majority', 'arm'], sort=False):
        out.append(f'majority {m} | minority: {a}')
        for r in sub.itertuples():
            line = f'  {100 * r.fraction:5.1f}%  GMP-Cor {r.gmp_mean:6.2f} +/- {r.gmp_sd:5.2f}'
            if a != 'none':
                line += (f'   delta {r.delta_mean:+6.2f} [{r.delta_min:+6.2f}, {r.delta_max:+6.2f}]'
                         f'{"*" if r.same_sign else " "}')
            if 0 < r.fraction < 1:
                line += f'   best-PC AUC {r.auc:.2f} (shuffled 95%: {r.auc_null95:.2f})'
            out.append(line)
        out.append('')
    out.append('parameters: ' + json.dumps(log['params']))
    with open(os.path.join(_RES, 'raw', stem + '.txt'), 'w') as fh:
        fh.write('\n'.join(out) + '\n')
    print('\n'.join(out[:-1]))
    print(stem, f'{time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
