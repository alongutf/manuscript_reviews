"""
Recompute only the Expira ("Exp t0") rows of the pseudobulk GMP-Cor run 20261216_150151 after
ampr, laci and gfp were removed from data_for_paper/Expira_biorep_t0A_filtered.csv.

The original run used one random generator (seed 0) for all datasets, with Expira last. The generator
is advanced through the other datasets without computing anything, so Expira gets the same cell
partitions as before. Rows of the six other datasets are copied from the original run.
Output: a new timestamped run in results/pseudobulk_gmp_cor/ (the original is not overwritten).
--check MATRIX.csv  computes Expira from another matrix (e.g. the original one), prints it next to the
                    original run and writes nothing.
"""
import os
for v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(v, '1')
import sys
import json
import datetime
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pseudobulk_gmp_cor as P  # noqa: E402

BASE = 'pseudobulk_gmp_cor_20261216_150151'
FILE = 'Expira_biorep_t0A_filtered.csv'
N_DRAWS, WORKERS = 20, 10
KEYS = ['condition', 'dataset', 'arm', 'm', 'N', 'p']


def job(a):
    i, mat = a
    np.random.seed(i)          # scrambling uses numpy's global generator
    return P.quiet_gmp(mat)


def tasks(X):
    """Same draws as pseudobulk_gmp_cor.run_dataset, matrices only."""
    rng = np.random.default_rng(P.SEED)
    for f in P.DATASETS:
        n = X.shape[0] if f == FILE else len(pd.read_csv(os.path.join(P.PAPER, f), usecols=[0]))
        for m in P.M_VALUES:
            N = n // m
            for draw in range(N_DRAWS):
                perm, pick = rng.permutation(n)[:N * m], rng.choice(n, N, replace=False)
                if f != FILE:
                    continue
                mean = X.mean(axis=0)
                order = np.argsort(X.var(axis=0) / np.where(mean > 0, mean, np.inf))[::-1]
                p = X.shape[1] if m == 1 else min(int(round(P.ALPHA * N)), X.shape[1])
                g = order[:p]
                for arm, mat in (('pseudobulk', X[perm].reshape(N, m, -1).sum(axis=1)[:, g]),
                                 ('single-cell, matched', X[pick][:, g])):
                    yield dict(dataset='Exp t0', condition='Exponential', arm=arm, m=m, N=N, p=p, draw=draw,
                               mean_detected_frac=float((mat > 0).mean())), mat


def summarise(df):
    df = df.assign(lam_ratio=df.lambda_max / df.lambda_max_scrambled)
    s = df.groupby(KEYS)[['gmp_cor', 'gmp_cor_per_gene', 'lam_ratio', 'n_modes_above_threshold',
                          'mean_detected_frac']].agg(['mean', 'std'])
    s.columns = [f'{a}_{"sd" if b == "std" else b}' for a, b in s.columns]
    return df, s.reset_index()


def main():
    check = sys.argv[sys.argv.index('--check') + 1] if '--check' in sys.argv else None
    path = check or os.path.join(P.PAPER, FILE)
    X = pd.read_csv(path, index_col=0).fillna(0.0).to_numpy(float)
    meta, mats = zip(*tasks(X))
    with ProcessPoolExecutor(WORKERS) as ex:
        res = list(ex.map(job, enumerate(mats), chunksize=2))
    new = pd.DataFrame([{**a, **b} for a, b in zip(meta, res)])
    old = pd.read_csv(os.path.join(P.OUT, 'raw', BASE + '.csv'))
    df, summ = summarise(pd.concat([old[old.dataset != 'Exp t0'], new], ignore_index=True)[
        [c for c in old.columns if c != 'lam_ratio']])
    _, so = summarise(old)
    cols = ['arm', 'm', 'gmp_cor_mean', 'gmp_cor_sd', 'mean_detected_frac_mean']
    print(X.shape)
    print(so[so.dataset == 'Exp t0'][cols].merge(summ[summ.dataset == 'Exp t0'][cols], on=['arm', 'm'],
                                                 suffixes=('_old', '_new')).round(3).to_string(index=False))
    if check:
        return
    ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    base = f'{P.STEM}_{ts}'
    pth = {k: os.path.join(P.OUT, d, f'{base}.{k}') for k, d in
           (('json', 'logs'), ('csv', 'raw'), ('txt', 'raw'), ('svg', 'figures'), ('png', 'figures'))}
    df.to_csv(pth['csv'], index=False)
    P.make_figure(summ, pth['svg'], pth['png'])
    cond = summ.groupby(['arm', 'condition', 'm'])[['gmp_cor_mean', 'gmp_cor_per_gene_mean',
                                                    'lam_ratio_mean']].mean().reset_index()
    fmt = dict(index=False, float_format=lambda v: f'{v:.3f}')
    open(pth['txt'], 'w').write('\n'.join([
        'PSEUDOBULK GMP-COR, FIXED ALPHA', f'timestamp {ts}',
        f'Exp t0 recomputed without ampr, laci, gfp; other datasets copied from {BASE}',
        f'alpha={P.ALPHA}, m={P.M_VALUES}, draws={N_DRAWS}, norm_sum={P.NORM_SUM}, seed={P.SEED}', '',
        'Per dataset (mean +/- sd over draws):', summ.to_string(**fmt), '', 'Condition means:',
        cond.to_string(**fmt)]) + '\n')
    json.dump(dict(script=os.path.abspath(__file__), timestamp=ts, copied_from=BASE, recomputed=['Exp t0'],
                   removed_genes=['ampr', 'laci', 'gfp'], expira_shape=list(X.shape), datasets=P.DATASETS,
                   m_values=P.M_VALUES, alpha=P.ALPHA, n_draws=N_DRAWS, norm_sum=P.NORM_SUM, seed=P.SEED,
                   scramble_seed='np.random.seed(task index)', workers=WORKERS, all_genes=False,
                   control_arm='N random single cells, same p genes', paths=pth,
                   per_draw=df.to_dict(orient='records'), summary=summ.to_dict(orient='records')),
              open(pth['json'], 'w'), indent=1, default=str)
    print(pth)


if __name__ == '__main__':
    main()
