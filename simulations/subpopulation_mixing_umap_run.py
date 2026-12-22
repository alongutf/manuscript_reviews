"""
UMAP of the "different wiring" mixture (Extended Data Fig. S6, panel B).

Regenerates, from the logged seeds, the REGULATED condition of
`subpopulation_mixing_run.py` (run subpopulation_mixing_50_50_20260714_164733): two
regulated sub-populations (rho = 0.8) with independently drawn hub networks, mixed 50/50.
That run stored only GMP-Cor values, so the cells are rebuilt here to embed them.

Checks and records:
  - GMP-Cor of A, B and the mixture, next to the values of the source run
  - gene means of the two groups: they are independent draws in the source run, so the two
    populations differ in wiring AND in gene means (documented, not changed here)
  - GMP-Cor of the pure populations at 1000 cells, because the source run compares 500-cell
    pure populations with a 1000-cell mixture

The embedding uses the same steps and parameters as panel A
(`inverted_subpopulation_mixing`): row-normalize, z-score, top 30 PCs, UMAP.

Outputs: results/simulation_results/{logs,raw}/subpopulation_mixing_umap_<timestamp>.*
"""
import os
import sys
import json
import datetime
import io
import contextlib

import numpy as np
import pandas as pd

_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, _REPO)
import src.simulations as s  # noqa: E402

_RES = os.path.join(_REPO, 'results', 'simulation_results')
SOURCE = os.path.join(_RES, 'logs', 'subpopulation_mixing_50_50_20260714_164733.json')
PANEL_A = os.path.join(_RES, 'logs', 'inverted_subpopulation_mixing_20260830_105044.json')
NORM_SUM = 100          # as in src.simulations.subpopulation_mixing
N_SCRAMBLE_SEEDS = 10   # the source run did not seed the scramble; report the spread


def gmp(x):
    """GMP-Cor over seeded scrambles: list of values."""
    out = []
    for k in range(N_SCRAMBLE_SEEDS):
        np.random.seed(k)
        with contextlib.redirect_stdout(io.StringIO()):
            out.append(s.gmp_cor(x, norm_sum=NORM_SUM)['gmp_cor'])
    return out


def main():
    import umap
    src = json.load(open(SOURCE, encoding='utf8'))
    p, reg = src['params'], src['regulated']
    up = json.load(open(PANEL_A, encoding='utf8'))['example']['umap_params']

    pops, pops_full = [], []
    for sig_seed, cnt_seed, n in ((p['seed_a'], p['count_seed_a'], p['n_cells_a']),
                                  (p['seed_b'], p['count_seed_b'], p['n_cells_b'])):
        sigma = s.generate_gram_hub_matrix(p['n_genes'], reg['rho'], p['shape'],
                                           p['hub_probability'], seed=sig_seed)
        for size, dest in ((n, pops), (p['n_cells'], pops_full)):
            dest.append(s.simulate_scRNA_data(n_cells=size, n_genes=p['n_genes'], sigma=sigma,
                                              dropout_rate=p['dropout_rate'], seed=cnt_seed)[1])
    a, b = pops
    mix = np.vstack([a, b])
    lab = np.r_[np.zeros(len(a), int), np.ones(len(b), int)]

    values = {k: gmp(x) for k, x in (('pure_a', a), ('pure_b', b), ('mixture', mix),
                                     ('pure_a_1000_cells', pops_full[0]),
                                     ('pure_b_1000_cells', pops_full[1]))}
    source = dict(pure_a=reg['gmp_cor_subpop_a'], pure_b=reg['gmp_cor_subpop_b'],
                  mixture=reg['gmp_cor_combined'])

    z = s._preprocess(mix, norm_sum=NORM_SUM)
    z = z[:, np.isfinite(z).all(axis=0)]
    _, _, vt = np.linalg.svd(z, full_matrices=False)
    emb = umap.UMAP(n_neighbors=up['n_neighbors'], min_dist=up['min_dist'], n_components=2,
                    random_state=up['random_state']).fit_transform(z @ vt[:up['n_pcs']].T)

    # fraction of the 15 nearest UMAP neighbours from the same population (0.5 = fully mixed)
    d = ((emb[:, None] - emb[None]) ** 2).sum(-1)
    np.fill_diagonal(d, np.inf)
    same = float((lab[np.argsort(d, 1)[:, :15]] == lab[:, None]).mean())
    mean_corr = float(pd.Series(a.mean(0)).corr(pd.Series(b.mean(0)), method='spearman'))

    ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    stem = f'subpopulation_mixing_umap_{ts}'
    log = dict(source_run=os.path.basename(SOURCE), params=dict(p, rho=reg['rho'], norm_sum=NORM_SUM,
               n_scramble_seeds=N_SCRAMBLE_SEEDS), umap_params=up,
               gmp_cor_source_run=source, gmp_cor_regenerated=values,
               same_population_neighbour_fraction=same,
               spearman_gene_means_a_vs_b=mean_corr,
               fraction_non_zero=float((mix > 0).mean()),
               example=dict(labels=lab.tolist(), umap=emb.tolist()))
    json.dump(log, open(os.path.join(_RES, 'logs', stem + '.json'), 'w'), indent=1)

    lines = ['DIFFERENT-WIRING MIXTURE: UMAP', f'source run: {log["source_run"]}', '',
             'GMP-Cor (median, range over 10 scrambles) | source run']
    for k, v in values.items():
        lines.append(f'  {k:<20} {np.median(v):6.2f} ({min(v):.2f}-{max(v):.2f}) | '
                     + (f'{source[k]:.2f}' if k in source else 'not run'))
    lines += ['', f'same-population fraction of 15 UMAP neighbours: {same:.3f} (0.5 = fully mixed)',
              f'Spearman of observed gene means, A vs B: {mean_corr:.3f}',
              f'fraction non-zero: {log["fraction_non_zero"]:.4f}',
              f'umap parameters: {up}', f'parameters: {json.dumps(log["params"])}']
    open(os.path.join(_RES, 'raw', stem + '.txt'), 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    print(stem)


if __name__ == '__main__':
    main()
