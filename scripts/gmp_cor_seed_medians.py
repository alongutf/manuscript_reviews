"""GMP-Cor of every data_for_paper sample over 10 scramble seeds, against data_metrics.csv.

One draw = one af.get_eig_dist call with the published settings (threshold = maximum of the
spectrum averaged over 10 scrambles). The eigenvalues are taken from the smaller Gram matrix
instead of a full SVD; they are the same numbers, only faster. "Published" values are read
from data_metrics.csv at git commit 903afc5, before the Expira correction.

Run from the repo root:  python scripts/gmp_cor_seed_medians.py
"""
import os
import sys

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[_v] = '2'

import contextlib
import io
import json
import platform
import subprocess
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime

warnings.filterwarnings('ignore')
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path[:0] = [HERE, REPO]

SEEDS = list(range(10))
EIG = dict(norm=True, log=False, norm_method='sum', norm_sum=1)
PUBLISHED = '903afc5:results/data_metrics/data_metrics.csv'
WORKERS = 5
OUT = os.path.join(REPO, 'results', 'gmp_cor_seed_medians')


def gram_pcs(m):
    n, p = m.shape
    g = m @ m.T if n <= p else m.T @ m
    pcs = np.zeros(p)
    pcs[:min(n, p)] = np.clip(np.linalg.eigvalsh(g / n)[::-1], 0, None)
    return pcs


def work(name):
    import src.analysis_functions as af
    from eigenvalue_permutation_test import load_matrix
    af.get_pcs = gram_pcs
    m, _ = load_matrix(os.path.join(REPO, 'data_for_paper', name))
    rows = []
    for s in SEEDS:
        np.random.seed(s)
        with contextlib.redirect_stdout(io.StringIO()):
            pcs, scr, _ = af.get_eig_dist(m.copy(), **EIG)
        t = scr.max()
        rows.append(dict(file_name=name, seed=s, gmp_cor=float((pcs[pcs > t] - t).sum()),
                         n_above=int((pcs > t).sum()), max_ev=float(pcs.max()), threshold=float(t)))
    return rows


def main():
    t0 = time.time()
    old = pd.read_csv(io.StringIO(subprocess.check_output(
        ['git', 'show', PUBLISHED], cwd=REPO).decode()), index_col=0)
    names = sorted(old.file_name, key=lambda f: -os.path.getsize(os.path.join(REPO, 'data_for_paper', f)))
    with ProcessPoolExecutor(WORKERS) as ex:
        draws = pd.DataFrame([r for rows in ex.map(work, names) for r in rows])
    g = draws.groupby('file_name').gmp_cor
    res = old[['file_name', 'category', 'sum_denoised_ev', 'gmp_cor_ci', 'max_ev']].rename(
        columns=dict(sum_denoised_ev='published', max_ev='published_max_ev')).set_index('file_name')
    res['median'], res['sd'], res['min'], res['max'] = g.median(), g.std(), g.min(), g.max()
    res['diff'] = res['median'] - res.published
    res['diff_pct'] = 100 * res['diff'] / res.published.where(res.published > 0)
    res['published_in_range'] = (res.published >= res['min']) & (res.published <= res['max'])
    res['max_ev_diff'] = draws.groupby('file_name').max_ev.first() - res.published_max_ev
    for d in ('raw', 'logs'):
        os.makedirs(os.path.join(OUT, d), exist_ok=True)
    tag = 'gmp_cor_seed_medians_' + datetime.now().strftime('%Y%m%d_%H%M%S')
    draws.to_csv(os.path.join(OUT, 'raw', tag + '_draws.csv'), index=False)
    res.to_csv(os.path.join(OUT, 'raw', tag + '.csv'))
    with open(os.path.join(OUT, 'logs', tag + '.json'), 'w') as f:
        json.dump(dict(experiment=tag, script='scripts/gmp_cor_seed_medians.py', published=PUBLISHED,
                       note='Expira: draws use the corrected matrix (ampr, laci, gfp removed); the '
                            'published value is from the uncorrected one',
                       parameters=dict(seeds=SEEDS, scrambles_per_draw=10, get_eig_dist=EIG,
                                       workers=WORKERS, blas_threads=2),
                       environment=dict(python=platform.python_version(), numpy=np.__version__),
                       runtime_sec=round(time.time() - t0, 1),
                       results=json.loads(res.reset_index().to_json(orient='records'))), f, indent=1)
    print(tag, '{:.0f}s'.format(time.time() - t0))
    print(res.round(3).to_string())


if __name__ == '__main__':
    main()
