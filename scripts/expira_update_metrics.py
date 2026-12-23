"""Remove ampr, laci, gfp from data_for_paper/Expira_biorep_t0A_filtered.csv and recompute
its row in results/data_metrics/data_metrics.csv.

The published drop list is exact-case, so the lower-case plasmid genes of this one matrix
were kept by mistake (authors, 2026-12-21). All other genes and all other matrices stay as
they are. The uncorrected matrix is in git (commit 903afc5 and earlier).

Row columns
    max_ev, max_ev_scrambled, eig_diff, sum_denoised_ev (= GMP-Cor), fraction_non-zero, ks_*
        one af.get_eig_dist call (10 averaged scrambles), as for the other rows. The scramble
        is random, so 10 seeds are run and the run closest to the median GMP-Cor is used.
        ks_* = ks_2samp(observed spectrum, scrambled spectrum).
    permutation_p, sigma_lambda_max_scr, mean_lambda_max_scr, n_above_threshold, gmp_cor_ci
        B = 2000 permutations, same code and seed as eigenvalue_permutation_full_B2000.py;
        definitions as in add_permutation_metrics.py.

Usage (repo root):
    python scripts/expira_update_metrics.py matrix              remove the columns
    python scripts/expira_update_metrics.py compute <csv> <tag> compute, write results only
    python scripts/expira_update_metrics.py apply <log.json>    write the row
    python scripts/expira_update_metrics.py spectrum <raw.npz>  write ev_data/<sample>.npy
    python scripts/expira_update_metrics.py permutation         rerun this sample's B=2000
        permutations and replace it in the published run; other samples are not touched
"""
import json
import os
import platform
import sys
from datetime import datetime

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '4')

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path[:0] = [HERE, REPO]

NAME = 'Expira_biorep_t0A_filtered.csv'
MATRIX = os.path.join(REPO, 'data_for_paper', NAME)
METRICS = os.path.join(REPO, 'results', 'data_metrics', 'data_metrics.csv')
OUT = os.path.join(REPO, 'results', 'expira_gene_filter')
DROP = ['ampr', 'laci', 'gfp']
SEEDS = list(range(10))
B, PERM_SEED = 2000, 20261823      # seed of this sample in the published B=2000 run
EIG = dict(norm=True, log=False, norm_method='sum', norm_sum=1)


def matrix():
    """Cut the three columns at text level, so every other value is unchanged."""
    with open(MATRIX, newline='') as f:
        rows = [line.split(',') for line in f.read().split('\n')]
    header = rows[0]
    missing = [g for g in DROP if header.count(g) != 1]
    if missing:
        raise SystemExit('not found exactly once, nothing changed: {}'.format(missing))
    cut = {header.index(g) for g in DROP}
    text = '\n'.join(','.join(v for i, v in enumerate(r) if i not in cut) if len(r) > 1 else r[0]
                     for r in rows)
    with open(MATRIX, 'w', newline='') as f:
        f.write(text)
    print('{} genes -> {}'.format(len(header) - 1, len(header) - 1 - len(cut)))


def compute(path, tag):
    import src.analysis_functions as af
    from scipy.stats import ks_2samp
    from eigenvalue_permutation_test import load_matrix, prep, scramble, spec

    m, _ = load_matrix(path)
    runs, spectra = [], []
    for s in SEEDS:
        np.random.seed(s)
        pcs, scr, fnz = af.get_eig_dist(m.copy(), **EIG)
        t = scr.max()
        ks = ks_2samp(pcs, scr)
        runs.append({'seed': s, 'max_ev': float(pcs.max()), 'max_ev_scrambled': float(t),
                     'eig_diff': float(pcs.max() - t),
                     'sum_denoised_ev': float((pcs[pcs > t] - t).sum()),
                     'fraction_non-zero': float(fnz),
                     'ks_statistic': float(ks[0]), 'ks_pvalue': float(ks[1])})
        spectra.append(np.array([pcs, scr]))
    g = np.array([r['sum_denoised_ev'] for r in runs])
    pick = int(np.argmin(abs(g - np.median(g))))

    M = prep(m)
    obs = spec(M)
    rng = np.random.default_rng(PERM_SEED)
    null = np.array([spec(scramble(M, rng))[0] for _ in range(B)])
    sigma, thr = float(null.std(ddof=1)), float(null.mean())
    n = int((obs > thr).sum())

    row = {k: v for k, v in runs[pick].items() if k != 'seed'}
    row.update(permutation_p=float((1 + (null >= obs[0]).sum()) / (B + 1)),
               sigma_lambda_max_scr=sigma, mean_lambda_max_scr=thr,
               n_above_threshold=n, gmp_cor_ci=float(np.sqrt(n) * sigma))
    stamp = datetime.now().strftime('%Y%m%d_%H%M%S')
    base = '{}_{}'.format(tag, stamp)
    log = dict(experiment=base, script='scripts/expira_update_metrics.py',
               matrix=os.path.relpath(path, REPO), cells=int(M.shape[0]), genes=int(M.shape[1]),
               parameters=dict(removed_genes=DROP, seeds=SEEDS, get_eig_dist=EIG,
                               selected_seed=runs[pick]['seed'],
                               selection='run closest to the median GMP-Cor (first if tied)',
                               B=B, permutation_seed=PERM_SEED),
               environment=dict(python=platform.python_version(), numpy=np.__version__),
               gmp_cor_over_seeds=dict(median=float(np.median(g)), mean=float(g.mean()),
                                       sd=float(g.std(ddof=1)), min=float(g.min()), max=float(g.max())),
               gmp_cor_at_mean_null_threshold=float((obs[obs > thr] - thr).sum()),
               row=row, runs=runs)
    with open(os.path.join(OUT, 'logs', base + '.json'), 'w') as f:
        json.dump(log, f, indent=1)
    np.savez_compressed(os.path.join(OUT, 'raw', base + '.npz'),
                        spectrum=spectra[pick], null_lambda_1=null)
    with open(os.path.join(OUT, 'raw', base + '.txt'), 'w') as f:
        f.write(json.dumps({k: v for k, v in log.items() if k != 'runs'}, indent=1) + '\n')
    print(base, json.dumps({k: log[k] for k in ('cells', 'genes', 'gmp_cor_over_seeds',
                                                'gmp_cor_at_mean_null_threshold', 'row')}, indent=1))


def apply(log_path):
    """Replace this sample's row; every other line is written back unchanged."""
    with open(log_path) as f:
        row = json.load(f)['row']
    with open(METRICS, newline='') as f:
        lines = f.read().split('\n')
    header = lines[0].split(',')
    hit = [i for i, l in enumerate(lines) if NAME in l.split(',')]
    assert len(hit) == 1
    vals = dict(zip(header, lines[hit[0]].split(',')))
    six = ('max_ev', 'max_ev_scrambled', 'eig_diff', 'sum_denoised_ev', 'fraction_non-zero')
    for k, v in row.items():
        assert k in vals, k
        vals[k] = '{:.6f}'.format(v) if k in six else repr(v)
    print('old', lines[hit[0]])
    lines[hit[0]] = ','.join(vals[h] for h in header)
    print('new', lines[hit[0]])
    with open(METRICS, 'w', newline='') as f:
        f.write('\n'.join(lines))


def spectrum(npz_path):
    """Save the [observed, scrambled] spectra behind the data_metrics row to ev_data/."""
    a = np.load(npz_path)['spectrum']
    np.save(os.path.join(REPO, 'ev_data', NAME[:-4] + '.npy'), a)
    print('ev_data', a.shape, 'lambda_max', a[0].max(), 'threshold', a[1].max())


def permutation(tag='eigenvalue_permutation_B2000_20260823_132215'):
    import pandas as pd
    from scipy.stats import mannwhitneyu
    from eigenvalue_permutation_append import summarise
    from eigenvalue_permutation_full_B2000 import OUT as PERM, _work

    name = NAME[:-4]
    raw = os.path.join(PERM, 'raw', tag)
    log_path = os.path.join(PERM, 'logs', tag + '.json')
    with open(log_path) as f:
        log = json.load(f)
    assert log['parameters']['B'] == B
    assert log['parameters']['seed_per_sample'][name] == PERM_SEED

    def table(df):
        return df.to_string(index=False, float_format=lambda x: '{:.6g}'.format(x))

    old = pd.read_csv(raw + '.csv')
    with open(raw + '.txt') as f:
        txt = f.read()
    assert txt.count(table(old)) == 1

    r = _work((name, B, PERM_SEED))     # also asserts that ev_data matches the matrix
    titles = pd.read_excel(os.path.join(REPO, 'ev_data', 'titles.xlsx')).set_index('file_name')
    row, entry, title, cat, obs, d, _ = summarise(name, r, titles, B)

    new = {
        '.csv': [list(row.values())],
        '_rank1.csv': [(name, title, cat, b, float(d[b, 0])) for b in range(B)],
        '_observed.csv': [(name, title, cat, k + 1, float(v)) for k, v in enumerate(obs)],
        '_null_moments.csv': [
            (name, k + 1, float(r['mean_full'][k]), float(r['sd_full'][k]), float(r['min_full'][k]),
             float(r['max_full'][k]), int(r['n_above_full'][k])) for k in range(r['n_ranks_full'])]}
    out = {}
    for suffix, rows in new.items():    # text level: lines of other samples stay as they are
        with open(raw + suffix, newline='') as f:
            lines = f.read().split('\n')
        eol = '\r' if lines[0].endswith('\r') else ''
        hit = [i for i, l in enumerate(lines) if l.startswith(name + ',')]
        assert len(hit) == len(rows) and hit[-1] - hit[0] + 1 == len(hit), suffix
        if suffix == '.csv':
            assert lines[0].rstrip('\r').split(',') == list(row)
        lines[hit[0]:hit[-1] + 1] = [','.join(map(str, x)) + eol for x in rows]
        out[suffix] = '\n'.join(lines)
    draws = dict(np.load(raw + '_null_draws.npz'))
    assert draws[name].shape == d.shape
    draws[name] = d

    for suffix, text in out.items():
        with open(raw + suffix, 'w', newline='') as f:
            f.write(text)
    np.savez_compressed(raw + '_null_draws.npz', **draws)

    df = pd.read_csv(raw + '.csv')
    gr, gd = df[df.cat == 'r'].z_1.values, df[df.cat == 'd'].z_1.values
    u, p = mannwhitneyu(gd, gr, alternative='less')
    group = dict(log['group_comparison'], median_z1_regulated=float(np.median(gr)),
                 median_z1_dysregulated=float(np.median(gd)), mannwhitney_U=float(u), p_value=float(p))
    txt = txt.replace(table(old), table(df))
    for k, v in log['group_comparison'].items():
        assert txt.count('  {}: {}\n'.format(k, v)) == 1, k
        txt = txt.replace('  {}: {}\n'.format(k, v), '  {}: {}\n'.format(k, group[k]))
    with open(raw + '.txt', 'w') as f:
        f.write(txt)
    log['results'][name] = entry
    log['group_comparison'] = group
    log.setdefault('replaced', []).append(dict(
        timestamp=datetime.now().strftime('%Y%m%d_%H%M%S'), sample=name, B=B, seed=PERM_SEED,
        script='scripts/expira_update_metrics.py', runtime_sec=r['runtime_sec'],
        environment=dict(python=platform.python_version(), numpy=np.__version__,
                         platform=platform.platform()),
        reason='plasmid genes ampr, laci, gfp removed from the matrix (1997 -> 1994 genes); '
               'other samples not recomputed'))
    with open(log_path, 'w') as f:
        json.dump(log, f, indent=2)
    print(pd.Series(row).to_string())
    print(group)


if __name__ == '__main__':
    dict(matrix=matrix, compute=compute, apply=apply, spectrum=spectrum,
         permutation=permutation)[sys.argv[1]](*sys.argv[2:])
