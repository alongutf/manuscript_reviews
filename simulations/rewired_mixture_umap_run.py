"""
Wiring-only mixture for Extended Data Fig. S6 panel B: the counterpart of panel A.

Panel A (`inverted_subpopulation_mixing_run.py`, sigma_mode 'shared'): two populations with
the SAME gene network and DIFFERENT gene means. Here: the SAME gene means and a DIFFERENT
network. All other parameters are read from the panel A log, so the two panels differ only in
what separates the populations.

Population B has the correlation matrix of population A with the gene identities reassigned
(arm 'strat' of rewired_mixture_matched_modules_pilot.py): module sizes, strengths and hubs
are identical, only which genes belong to which module changes. Genes are swapped within
expression-rank bins of 20, so every module also keeps its expression profile.

Outputs: results/simulation_results/{logs,raw}/rewired_mixture_umap_<timestamp>.*
"""
import os
for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '2')
import sys
import json
import datetime
import io
import contextlib
from multiprocessing import Pool

import numpy as np

_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, _REPO)
import src.simulations as s  # noqa: E402

_RES = os.path.join(_REPO, 'results', 'simulation_results')
PANEL_A = os.path.join(_RES, 'logs', 'inverted_subpopulation_mixing_20260830_105044.json')
N_REPEATS = 5
BIN = 20                 # expression-rank bin within which genes are swapped
RELABEL_SEED = 0
_chol = {}


def _mvn(mean, cov, size):
    """Multivariate normal by Cholesky: same distribution as numpy's, faster, and the draw
    does not depend on the platform's SVD."""
    if id(cov) not in _chol:
        _chol[id(cov)] = np.linalg.cholesky(cov + 1e-9 * np.eye(len(cov)))
    return np.random.standard_normal((size, len(cov))) @ _chol[id(cov)].T


def relabel(mu):
    rng = np.random.default_rng(RELABEL_SEED)
    r = np.argsort(mu)
    o = np.empty(len(mu), int)
    for i in range(0, len(mu), BIN):
        o[r[i:i + BIN]] = rng.permutation(r[i:i + BIN])
    return o             # o[i] = gene that takes network position i


def one_repeat(args):
    rep, p = args
    np.random.multivariate_normal = _mvn
    mu = s.draw_gene_means(p['n_genes'], seed=p['mu_seed'], inv_gamma_scale=p['inv_gamma_scale'])
    sigma = s.generate_gram_hub_matrix(p['n_genes'], p['rho_high'], p['shape'],
                                       p['hub_probability'], seed=p['seed_a'])
    o = relabel(mu)
    kw = dict(n_cells=p['n_cells'], n_genes=p['n_genes'], sigma=sigma,
              dropout_rate=p['dropout_rate'])
    a = s.simulate_scRNA_data(seed=p['count_seed_a'] + 100 * rep, gene_mu=mu, **kw)[1]
    x = s.simulate_scRNA_data(seed=p['count_seed_b'] + 100 * rep, gene_mu=mu[o], **kw)[1]
    b = np.empty_like(x)
    b[:, o] = x
    h = p['n_cells'] // 2
    mix = np.vstack([a[:h], b[:h]])
    lab = np.r_[np.zeros(h, int), np.ones(h, int)]
    rec = dict(repeat=rep, fraction_non_zero=float((mix > 0).mean()),
               genes_per_cell=float((mix > 0).sum(1).mean()))
    np.random.seed(10_000 + rep)                       # scramble draws
    with contextlib.redirect_stdout(io.StringIO()):
        for k, m in (('pure_a', a), ('pure_b', b), ('mixture', mix)):
            rec[k] = s.gmp_cor(m, norm_sum=p['norm_sum'])['gmp_cor']
    if rep == 0:
        import umap
        up = p['umap_params']
        z = s._preprocess(mix, norm_sum=p['norm_sum'])
        z = z[:, np.isfinite(z).all(axis=0)]
        vt = np.linalg.svd(z, full_matrices=False)[2]
        emb = umap.UMAP(n_neighbors=up['n_neighbors'], min_dist=up['min_dist'], n_components=2,
                        random_state=up['random_state']).fit_transform(z @ vt[:up['n_pcs']].T)
        rec['example'] = dict(labels=lab.tolist(), umap=emb.tolist(), umap_params=up,
                              same_population_neighbour_fraction=neighbour_fraction(emb, lab))
        pos = np.argsort(o)                            # network position of each gene in B
        r_b = sigma[np.ix_(pos, pos)]
        iu = np.triu_indices(len(mu), 1)
        rec['checks'] = dict(
            spearman_gene_means=float(s.scipy_stats.spearmanr(a.mean(0), b.mean(0)).statistic),
            corr_of_networks=float(np.corrcoef(sigma[iu], r_b[iu])[0, 1]),
            genes_keeping_position=float((o == np.arange(len(o))).mean()))
    return rec


def neighbour_fraction(emb, lab, k=15):
    """Mean fraction of the k nearest UMAP neighbours from the same population (0.5 = mixed)."""
    d = ((emb[:, None] - emb[None]) ** 2).sum(-1)
    np.fill_diagonal(d, np.inf)
    return float((lab[np.argsort(d, 1)[:, :k]] == lab[:, None]).mean())


def main():
    src = json.load(open(PANEL_A, encoding='utf8'))
    p = dict(src['params'], umap_params=src['example']['umap_params'])
    with Pool(3) as pool:
        recs = pool.map(one_repeat, [(r, p) for r in range(N_REPEATS)], chunksize=1)
    ex, checks = recs[0].pop('example'), recs[0].pop('checks')
    ref = np.asarray(src['example']['umap']), np.asarray(src['example']['labels'])
    stats = {k: dict(mean=float(np.mean([r[k] for r in recs])),
                     sd=float(np.std([r[k] for r in recs], ddof=1)))
             for k in ('pure_a', 'pure_b', 'mixture', 'fraction_non_zero', 'genes_per_cell')}
    ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    stem = f'rewired_mixture_umap_{ts}'
    log = dict(params=dict(p, n_repeats=N_REPEATS, relabel_bin=BIN, relabel_seed=RELABEL_SEED,
                           mvn='cholesky', scramble_seed='10000 + repeat',
                           parameters_from=os.path.basename(PANEL_A)),
               summary=stats, records=recs, checks=checks, example=ex,
               panel_a_same_population_neighbour_fraction=neighbour_fraction(*ref))
    json.dump(log, open(os.path.join(_RES, 'logs', stem + '.json'), 'w'), indent=1)
    out = ['WIRING-ONLY 50/50 MIXTURE (same gene means, different network)', '',
           f'mean +/- SD over {N_REPEATS} count draws']
    out += [f'  {k:<18} {v["mean"]:8.3f} +/- {v["sd"]:.3f}' for k, v in stats.items()]
    out += ['', f'checks: {checks}',
            f'same-population fraction of 15 UMAP neighbours: '
            f'{ex["same_population_neighbour_fraction"]:.3f} '
            f'(panel A: {log["panel_a_same_population_neighbour_fraction"]:.3f}; 0.5 = mixed)',
            '', f'parameters: {json.dumps(log["params"])}']
    open(os.path.join(_RES, 'raw', stem + '.txt'), 'w').write('\n'.join(out) + '\n')
    print('\n'.join(out), '\n' + stem)


if __name__ == '__main__':
    main()
