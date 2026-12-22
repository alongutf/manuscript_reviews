"""GMP-Cor per Leiden cluster of the CURRENT Figure 1H UMAP (Reviewer #5, comment 2.3).

UMAP : scanpy/umap_coordinates_shx_paper_barcodes_20260818_142615.csv
       (scripts/umap_paper_barcodes.py, data_for_paper barcodes, 3 clusters)
Counts: data_for_paper/sample_*_filtered.csv, matched by barcode (index + '-' + batch)

Batch labels: the UMAP file calls sample_2b 'exp'. sample_2b is a Reg-Arrest sample,
so it is relabelled 'reg3' here and counted as Reg-Arrest.

Gene panel: intersection of the five data_for_paper panels, minus
  published drop list : 16s_mature, 16s_unprocessed, LELOBEKK
  reporter genes      : YFP, tetR   (plasmid-borne in this strain set; see --keep-reporters)
  optional            : tmRNA       (--drop-tmrna, sensitivity only: chromosomal, but
                                     10-38% of counts, so it dominates sum normalisation)
One panel for every group, so p is identical everywhere.

GMP-Cor = sum_i max(lambda_i - lambda_max^scr, 0), af.get_eig_dist with the published
settings (norm_method='sum', norm_sum=1, rep=10 scrambles averaged).

Every group is evaluated at the SAME n (--n) over --draws independent cell draws, because
GMP-Cor depends on n through the Marchenko-Pastur edge and Dis-Arrest values are
known to vary strongly between draws (dis_arrest_cluster_test). Groups smaller than n
are skipped. Two depth-matched comparisons (cells drawn equally from shared depth deciles)
check whether cluster differences are depth differences.

Outputs (results/cluster_gmp_cor/):
  cluster_gmp_cor_fig1h_<ts>.txt   summary
  cluster_gmp_cor_fig1h_<ts>.csv   one row per group x draw
  cluster_gmp_cor_fig1h_<ts>.json  all parameters + summary table
"""
import argparse
import contextlib
import datetime
import io
import json
import multiprocessing as mp
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import src.analysis_functions as af  # noqa: E402

UMAP = os.path.join(ROOT, 'scanpy', 'umap_coordinates_shx_paper_barcodes_20260818_142615.csv')
PAPER = os.path.join(ROOT, 'data_for_paper')
OUTDIR = os.path.join(ROOT, 'results', 'cluster_gmp_cor')
BATCH_FILE = {'exp': 'sample_2b_filtered.csv', 'dis1': 'sample_13a_filtered.csv',
              'dis2': 'sample_15a_filtered.csv', 'reg1': 'sample_13b_filtered.csv',
              'reg2': 'sample_15b_filtered.csv'}
BATCH_RENAME = {'exp': 'reg3'}           # sample_2b is Reg-Arrest
CONDITION = {'dis1': 'Dis', 'dis2': 'Dis', 'reg1': 'Reg', 'reg2': 'Reg', 'reg3': 'Reg'}
PUBLISHED_DROP = ['16s_mature', '16s_unprocessed', 'LELOBEKK']
REPORTERS = ['YFP', 'tetR']


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--n', type=int, default=750, help='cells per draw, all groups')
    p.add_argument('--draws', type=int, default=15)
    p.add_argument('--n-depth', type=int, default=400, help='cells per depth-matched draw')
    p.add_argument('--seed', type=int, default=0)
    p.add_argument('--norm-sum', type=float, default=1.0)
    p.add_argument('--drop-tmrna', action='store_true')
    p.add_argument('--keep-reporters', action='store_true')
    p.add_argument('--exclude-2b', action='store_true',
                   help='drop sample_2b (UMAP batch "exp") cells; panel = intersection of the other 4. '
                        'The UMAP coordinates and Leiden labels are kept as computed.')
    p.add_argument('--clusters-only', action='store_true',
                   help='evaluate only the whole clusters: no split by condition, no controls, '
                        'no depth-matched comparisons')
    p.add_argument('--jobs', type=int, default=1,
                   help='worker processes (one BLAS thread each). Cell draws and seeds are fixed before '
                        'the work is distributed, so results do not depend on this.')
    return p.parse_args()


def load(args):
    """Return counts (cells x panel genes), per-cell table, and the gene panel."""
    um = pd.read_csv(UMAP, index_col=0)
    batch_file = {b: f for b, f in BATCH_FILE.items() if not (args.exclude_2b and b == 'exp')}
    mats = {b: pd.read_csv(os.path.join(PAPER, f), index_col=0) for b, f in batch_file.items()}
    drop = PUBLISHED_DROP + ([] if args.keep_reporters else REPORTERS) \
        + (['tmRNA'] if args.drop_tmrna else [])
    panel = sorted(set.intersection(*[set(m.columns) for m in mats.values()]) - set(drop))
    blocks, rows = [], []
    match = {}
    for b, m in mats.items():
        sub = um[um['batch'] == b]
        bc = [i.rsplit('-', 1)[0] for i in sub.index]
        ok = [c in m.index for c in bc]
        match[b] = (int(np.sum(ok)), len(bc), len(m))
        bc = [c for c, k in zip(bc, ok) if k]
        sub = sub[ok]
        blocks.append(m.loc[bc, panel].to_numpy(float))
        nb = BATCH_RENAME.get(b, b)
        rows.append(pd.DataFrame({'barcode': bc, 'batch': nb, 'condition': CONDITION[nb],
                                  'cluster': sub['cluster'].to_numpy()}))
    X = np.vstack(blocks)
    cells = pd.concat(rows, ignore_index=True)
    cells['panel_counts'] = X.sum(1)
    cells['detected'] = (X > 0).sum(1)
    return X, cells, panel, drop, match


def gmp(m, norm_sum, seed):
    np.random.seed(seed)
    with contextlib.redirect_stdout(io.StringIO()):
        pcs, pcs1, frac = af.get_eig_dist(m, norm=True, norm_method='sum', norm_sum=norm_sum)
    t = float(pcs1.max())
    return dict(gmp_cor=float(np.sum(np.maximum(pcs - t, 0))), lam1=float(pcs.max()),
                lam_scr=t, n_above=int(np.sum(pcs > t)), p_used=int(len(pcs)))


_X = None


def _init_worker(X):
    global _X
    _X = X


def _task(t):
    idx, norm_sum, seed = t
    return gmp(_X[idx], norm_sum, seed)


def run_tasks(X, tasks, jobs):
    if jobs <= 1:
        _init_worker(X)
        return [_task(t) for t in tasks]
    for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
        os.environ[v] = '1'              # read by numpy when the spawned workers import it
    out = []
    with mp.get_context('spawn').Pool(jobs, _init_worker, (X,)) as pool:
        for i, g in enumerate(pool.imap(_task, tasks), 1):
            out.append(g)
            if i % 25 == 0 or i == len(tasks):
                print(f'  {i}/{len(tasks)} GMP-Cor evaluations', flush=True)
    return out


def depth_matched(idx_a, idx_b, depth, n, rng):
    """Draw n cells from each of two groups, equally from shared log-depth deciles."""
    d = np.log10(depth + 1)
    edges = np.quantile(np.concatenate([d[idx_a], d[idx_b]]), np.linspace(0, 1, 11))
    edges[-1] += 1e-9
    ba, bb = np.digitize(d[idx_a], edges) - 1, np.digitize(d[idx_b], edges) - 1
    per = [min((ba == k).sum(), (bb == k).sum()) for k in range(10)]
    scale = min(1.0, n / max(sum(per), 1))
    take = [int(np.floor(c * scale)) for c in per]
    sa = np.concatenate([rng.choice(idx_a[ba == k], t, replace=False) for k, t in enumerate(take) if t])
    sb = np.concatenate([rng.choice(idx_b[bb == k], t, replace=False) for k, t in enumerate(take) if t])
    return sa, sb


def main():
    args = parse_args()
    ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    stem = 'cluster_gmp_cor_fig1h' + ('_notmrna' if args.drop_tmrna else '') \
        + ('_no2b' if args.exclude_2b else '') + ('_clusters' if args.clusters_only else '')
    X, cells, panel, drop, match = load(args)
    rng = np.random.default_rng(args.seed)
    cl, cond, bt = cells['cluster'].to_numpy(), cells['condition'].to_numpy(), cells['batch'].to_numpy()
    groups = {}
    for c in sorted(np.unique(cl)):
        groups[f'cluster {c}: all'] = np.where(cl == c)[0]
        if args.clusters_only:
            continue
        groups[f'cluster {c}: Dis'] = np.where((cl == c) & (cond == 'Dis'))[0]
        groups[f'cluster {c}: Reg'] = np.where((cl == c) & (cond == 'Reg'))[0]
        if not args.exclude_2b:
            groups[f'cluster {c}: Reg excl. 2b'] = np.where((cl == c) & (cond == 'Reg') & (bt != 'reg3'))[0]
    if not args.clusters_only:
        groups['control: all Dis cells'] = np.where(cond == 'Dis')[0]
        groups['control: all Reg cells'] = np.where(cond == 'Reg')[0]
        groups['control: all cells'] = np.arange(len(cells))
        for b in [b for b in ['dis1', 'dis2', 'reg1', 'reg2', 'reg3'] if b in set(bt)]:
            groups[f'sample: {b}'] = np.where(bt == b)[0]

    # fix every cell draw first (same rng order as a serial run), then evaluate them all
    pairs = [('cluster 0: Dis', 'cluster 2: Dis'), ('cluster 0: Reg', 'cluster 1: Reg'),
             ('cluster 0: Dis', 'cluster 0: Reg')]
    if args.clusters_only:
        pairs = []
    depth = cells['panel_counts'].to_numpy()
    tasks, keys = [], []
    for name, idx in groups.items():
        if len(idx) >= args.n:
            for r in range(args.draws):
                keys.append((name, r))
                tasks.append((rng.choice(idx, args.n, replace=False), args.norm_sum, args.seed * 1000 + r))
    for a, b in pairs:
        for r in range(args.draws):
            sa, sb = depth_matched(groups[a], groups[b], depth, args.n_depth, rng)
            keys += [(a, b, r, 'a'), (a, b, r, 'b')]
            tasks += [(sa, args.norm_sum, 50000 + r), (sb, args.norm_sum, 60000 + r)]
    n_cells = {k: len(t[0]) for k, t in zip(keys, tasks)}
    res = dict(zip(keys, run_tasks(X, tasks, args.jobs)))

    records, summary = [], []
    for name, idx in groups.items():
        info = dict(group=name, pool=len(idx),
                    pct_dis=float(100 * np.mean(cond[idx] == 'Dis')) if len(idx) else np.nan,
                    med_counts=float(np.median(cells['panel_counts'].to_numpy()[idx])) if len(idx) else np.nan,
                    med_detected=float(np.median(cells['detected'].to_numpy()[idx])) if len(idx) else np.nan)
        if len(idx) < args.n:
            summary.append({**info, 'status': f'skipped (pool < n={args.n})'})
            print(f'{name:28s} pool {len(idx):5d}  skipped', flush=True)
            continue
        vals = []
        for r in range(args.draws):
            g = res[(name, r)]
            vals.append(g)
            records.append({'group': name, 'draw': r, **g})
        gv = np.array([v['gmp_cor'] for v in vals])
        summary.append({**info, 'status': 'ok', 'gmp_mean': gv.mean(), 'gmp_sd': gv.std(ddof=1),
                        'gmp_median': float(np.median(gv)), 'gmp_min': gv.min(), 'gmp_max': gv.max(),
                        'lam1_mean': float(np.mean([v['lam1'] for v in vals])),
                        'lam_scr_mean': float(np.mean([v['lam_scr'] for v in vals])),
                        'frac_draws_zero': float(np.mean(gv == 0)),
                        'p_used_median': float(np.median([v['p_used'] for v in vals]))})
        print(f'{name:28s} pool {len(idx):5d}  GMP-Cor {gv.mean():7.2f} +/- {gv.std(ddof=1):5.2f}'
              f'  median {np.median(gv):6.2f}  range {gv.min():.2f}-{gv.max():.2f}', flush=True)

    # depth checks
    depth_rows = []
    for a, b in pairs:
        ia, ib = groups[a], groups[b]
        u = mannwhitneyu(depth[ib], depth[ia]).statistic
        auc = u / (len(ia) * len(ib))
        ga, gb, nn = [], [], []
        for r in range(args.draws):
            nn.append(n_cells[(a, b, r, 'a')])
            ga.append(res[(a, b, r, 'a')]['gmp_cor'])
            gb.append(res[(a, b, r, 'b')]['gmp_cor'])
        depth_rows.append(dict(a=a, b=b, auc_depth_b_over_a=float(auc),
                               med_counts_a=float(np.median(depth[ia])), med_counts_b=float(np.median(depth[ib])),
                               n_matched=int(np.median(nn)),
                               gmp_a_mean=float(np.mean(ga)), gmp_a_sd=float(np.std(ga, ddof=1)),
                               gmp_b_mean=float(np.mean(gb)), gmp_b_sd=float(np.std(gb, ddof=1))))
        print(f'depth-matched {a} vs {b}: AUC {auc:.3f}  n {int(np.median(nn))}  '
              f'{np.mean(ga):.2f}+/-{np.std(ga, ddof=1):.2f} vs {np.mean(gb):.2f}+/-{np.std(gb, ddof=1):.2f}',
              flush=True)

    os.makedirs(OUTDIR, exist_ok=True)
    base = os.path.join(OUTDIR, f'{stem}_{ts}')
    pd.DataFrame(records).to_csv(base + '.csv', index=False)
    S, D = pd.DataFrame(summary), pd.DataFrame(depth_rows)
    comp = pd.crosstab(cells['batch'], cells['cluster'], margins=True)
    with open(base + '.txt', 'w', encoding='utf-8') as fh:
        w = lambda s='': fh.write(s + '\n')  # noqa: E731
        w('GMP-Cor per Leiden cluster, current Figure 1H UMAP')
        w(f'generated {ts}   script {os.path.abspath(__file__)}')
        w(f'UMAP   : {UMAP}')
        w(f'counts : data_for_paper, barcode match (matched, in UMAP, in matrix): {match}')
        w(f'panel  : {len(panel)} genes = intersection of {len(match)} panels minus {drop}')
        w(f'GMP-Cor: af.get_eig_dist(norm_method="sum", norm_sum={args.norm_sum}), rep=10 scrambles')
        w(f'n = {args.n} cells per draw for every group, {args.draws} draws; seed {args.seed}')
        if args.exclude_2b:
            w('sample_2b (UMAP batch "exp") EXCLUDED: its cells are dropped; UMAP coordinates and '
              'Leiden labels of the remaining cells are unchanged (clusters computed with 2b present).')
        else:
            w('sample_2b (UMAP batch "exp") is Reg-Arrest and is labelled reg3 here.')
        w('med_counts / med_detected = per-cell panel counts / genes detected (rRNA excluded).')
        w()
        w('Cluster composition (cells):')
        w(comp.to_string())
        w()
        w('GMP-Cor by group:')
        w(S.to_string(index=False, float_format=lambda v: f'{v:.2f}'))
        if depth_rows:
            w()
            w(f'Depth checks: AUC = P(depth in b > depth in a); depth-matched draws of up to '
              f'{args.n_depth} cells per group, equal counts per shared log-depth decile, {args.draws} draws.')
            w('Matched-n here is smaller than the main table, so compare a with b within a row only.')
            w(D.to_string(index=False, float_format=lambda v: f'{v:.3f}'))
    with open(base + '.json', 'w', encoding='utf-8') as fh:
        json.dump(dict(timestamp=ts, script=os.path.abspath(__file__), umap=UMAP, params=vars(args),
                       excluded_batches=['exp (sample_2b)'] if args.exclude_2b else [],
                       panel_size=len(panel), dropped=drop, barcode_match=match,
                       batch_rename=BATCH_RENAME, summary=summary, depth_checks=depth_rows,
                       composition=comp.to_dict()), fh, indent=2, default=float)
    print('wrote', base + '.{txt,csv,json}')


if __name__ == '__main__':
    main()
