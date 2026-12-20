"""
Cell-subsampling of GMP-Cor beyond 1,000 cells on an external dataset
(Reviewer #5, comment 2.3).

Question
--------
How does GMP-Cor change as the number of cells grows from 500 to 8,000, and from
what cell number is it stable? Our ProBac-seq matrices have only ~1,000 cells, so
we use the BacDrop K. pneumoniae MGH66 untreated sample (Ma et al., Cell 2023;
GEO GSE180237, GSM5456486), which has ~9,000 cells with >= 30 CDS UMIs.

Design
------
- Pool    : all barcodes with >= POOL_MIN_UMI total CDS UMIs, fixed once. Cells are
            drawn uniformly at random from this pool (NOT top-N by depth), so the
            depth distribution is the same at every n and only n changes.
- Genes   : the N_GENES genes with the highest mean (normalized) expression in the
            whole pool, fixed for every draw. get_eig_dist drops genes that are
            all-zero in a draw, so p_kept can be slightly below N_GENES at small n.
- Sizes   : CELL_SIZES, N_DRAWS seeded draws each, without replacement.
- GMP-Cor : sum(max(lambda_i - lambda*_scr, 0)), with the preprocessing of
            src.analysis_functions.get_eig_dist: drop all-zero genes/cells,
            row-normalize to NORM_SUM, z-transform genes, eigenvalues of the
            correlation matrix; null = mean spectrum of N_SCRAMBLES column
            scrambles, threshold = its maximum.
            Eigenvalues are computed from the p x p matrix (eigvalsh of Z'Z/n)
            instead of a full SVD of the n x p matrix. This gives identical
            eigenvalues and is much faster at n = 8,000. check_equivalence()
            verifies this against get_eig_dist on one draw.
            Scrambles use a seeded generator, so runs are reproducible.
- Extra   : analytic MP edge (1 + sqrt(p/n))^2, number of modes above threshold,
            and the participation ratio of the leading mode's cell scores
            (roughly, how many cells carry it).

Outputs (results/subsampling_experimental/):
  logs/bacdrop_subsampling_<ts>.json     all parameters + per-draw results
  raw/bacdrop_subsampling_<ts>.csv       per-draw results
  raw/bacdrop_subsampling_<ts>.txt       summary table
  figures/bacdrop_subsampling_<ts>.svg/.png
"""

import os
import sys
import gzip
import json
import time
import datetime

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

_REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, _REPO_ROOT)
from src import analysis_functions as af  # noqa: E402

# ── Parameters ───────────────────────────────────────────────────────────────
DATA_DIR = os.path.join(_REPO_ROOT, 'data', 'external', 'bacdrop_GSE180237')
DATA_FILE = os.path.join(DATA_DIR, 'GSM5456486_MGH66_Abx3_P1_align2._CDS.tsv.gz')
POOL_MIN_UMI = 30
N_GENES = 2000
CELL_SIZES = [500, 750, 1000, 1500, 2000, 3000, 4000, 6000, 8000]
N_DRAWS = 10
N_SCRAMBLES = 10          # same as get_eig_dist's rep
NORM_SUM = 50             # same as every other GMP-Cor in this project
DRAW_SEED = 2026
OUT_ROOT = os.path.join(_REPO_ROOT, 'results', 'subsampling_experimental')


# ── Data ─────────────────────────────────────────────────────────────────────
def load_pool():
    """Return (cells x genes int32 matrix, gene names, barcodes) for the pool.
    Cached as an .npz next to the raw file after the first read."""
    cache = os.path.join(DATA_DIR, f'mgh66_untreated_pool_umi{POOL_MIN_UMI}.npz')
    if os.path.exists(cache):
        z = np.load(cache, allow_pickle=False)
        return z['X'], z['genes'], z['barcodes'], int(z['n_barcodes_total'])
    with gzip.open(DATA_FILE, 'rt') as fh:
        bc = np.array(fh.readline().rstrip('\n').split('\t')[1:])
        rows, genes = [], []
        for line in fh:
            p = line.rstrip('\n').split('\t')
            genes.append(p[0])
            rows.append(np.array(p[1:], dtype=np.int32))
    G = np.vstack(rows)                       # genes x barcodes
    keep = G.sum(axis=0) >= POOL_MIN_UMI
    X = np.ascontiguousarray(G[:, keep].T)    # cells x genes
    genes, barcodes = np.array(genes), bc[keep]
    np.savez_compressed(cache, X=X, genes=genes, barcodes=barcodes,
                        n_barcodes_total=len(bc))
    return X, genes, barcodes, len(bc)


def select_genes(X):
    """Top N_GENES by mean of row-normalized expression over the whole pool."""
    Xn = X / X.sum(axis=1, keepdims=True)
    return np.sort(np.argsort(Xn.mean(axis=0))[::-1][:N_GENES])


# ── GMP-Cor ──────────────────────────────────────────────────────────────────
def preprocess(m):
    """Exactly get_eig_dist's preprocessing (filters, normalize, z-transform)."""
    m = m[:, (m > 0).sum(axis=0) >= 1]
    m = m[(m > 0).sum(axis=1) >= 1, :]
    fnz = float((m > 0).mean())
    m = af.normalize(m.astype(float), method='sum', target_sum=NORM_SUM)
    return af.z_transform(m), fnz


def eigvals(z):
    n = z.shape[0]
    return np.sort(np.linalg.eigvalsh(z.T @ z / n))[::-1].clip(min=0)


def gmp_cor_fast(m, rng):
    z, fnz = preprocess(m)
    n, p = z.shape
    w, v = np.linalg.eigh(z.T @ z / n)
    ev = np.sort(w)[::-1].clip(min=0)
    null = np.zeros(p)
    for _ in range(N_SCRAMBLES):
        zs = np.empty_like(z)
        for j in range(p):
            zs[:, j] = z[rng.permutation(n), j]
        null += eigvals(zs)
    null /= N_SCRAMBLES
    thr = null.max()
    above = ev[ev > thr]
    # participation ratio of the leading mode's cell scores
    s = z @ v[:, -1]
    pr = float((s ** 2).sum() ** 2 / (s ** 4).sum())
    return dict(n_cells=n, p_kept=p, gmp_cor=float((above - thr).sum()),
                gmp_cor_per_gene=float((above - thr).sum() / p),
                lambda_max=float(ev[0]), lambda_max_scrambled=float(thr),
                mp_edge=float((1 + np.sqrt(p / n)) ** 2),
                n_modes_above=int(above.size), top_mode_cell_pr=pr,
                fraction_non_zero=fnz)


def check_equivalence(sub):
    """Empirical eigenvalues must match get_eig_dist exactly; the scrambled
    threshold only to within scramble noise (different RNG)."""
    pcs, pcs1, _ = af.get_eig_dist(sub.astype(float), norm=True, log=False,
                                   norm_method='sum', norm_sum=NORM_SUM)
    z, _ = preprocess(sub)
    ev = eigvals(z)
    k = min(len(pcs), len(ev))
    max_abs = float(np.max(np.abs(np.sort(pcs)[::-1][:k] - ev[:k])))
    res = gmp_cor_fast(sub, np.random.default_rng(0))
    thr = pcs1.max()
    ref = float((pcs[pcs > thr] - thr).sum())
    return dict(max_abs_eigenvalue_diff=max_abs,
                threshold_get_eig_dist=float(thr),
                threshold_fast=res['lambda_max_scrambled'],
                gmp_cor_get_eig_dist=ref, gmp_cor_fast=res['gmp_cor'])


# ── Main ─────────────────────────────────────────────────────────────────────
def main():
    ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    name = f'bacdrop_subsampling_{ts}'
    for d in ('logs', 'raw', 'figures'):
        os.makedirs(os.path.join(OUT_ROOT, d), exist_ok=True)

    t0 = time.time()
    X, genes, barcodes, n_bc = load_pool()
    gidx = select_genes(X)
    Xg = X[:, gidx]
    print(f'pool: {X.shape[0]} cells (>= {POOL_MIN_UMI} UMI) of {n_bc} barcodes; '
          f'{len(gidx)} genes; median UMI/cell {np.median(X.sum(1)):.0f} '
          f'(panel {np.median(Xg.sum(1)):.0f})', flush=True)

    rng0 = np.random.default_rng(DRAW_SEED)
    eq = check_equivalence(Xg[rng0.choice(Xg.shape[0], 1000, replace=False)])
    print('equivalence check:', eq, flush=True)

    rows = []
    for n in CELL_SIZES:
        for d in range(N_DRAWS):
            seed = DRAW_SEED + 1000 * n + d
            rng = np.random.default_rng(seed)
            idx = rng.choice(Xg.shape[0], size=n, replace=False)
            r = gmp_cor_fast(Xg[idx], rng)
            r.update(n_requested=n, draw=d, seed=seed,
                     median_umi_panel=float(np.median(Xg[idx].sum(1))))
            rows.append(r)
            print(f'n={n:5d} draw={d}  GMP-Cor={r["gmp_cor"]:7.2f}  '
                  f'thr={r["lambda_max_scrambled"]:.3f}  modes={r["n_modes_above"]:3d}  '
                  f'topPR={r["top_mode_cell_pr"]:7.1f}  [{time.time()-t0:.0f}s]', flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT_ROOT, 'raw', name + '.csv'), index=False)

    agg = df.groupby('n_requested').agg(
        gmp_cor_mean=('gmp_cor', 'mean'), gmp_cor_sd=('gmp_cor', 'std'),
        gmp_cor_per_gene_mean=('gmp_cor_per_gene', 'mean'),
        p_kept_mean=('p_kept', 'mean'),
        lambda_max_mean=('lambda_max', 'mean'),
        threshold_mean=('lambda_max_scrambled', 'mean'),
        mp_edge=('mp_edge', 'mean'),
        n_modes_mean=('n_modes_above', 'mean'),
        top_mode_cell_pr_median=('top_mode_cell_pr', 'median'))
    agg['cv'] = agg['gmp_cor_sd'] / agg['gmp_cor_mean']
    agg['frac_of_n8000'] = agg['gmp_cor_mean'] / agg['gmp_cor_mean'].iloc[-1]
    with open(os.path.join(OUT_ROOT, 'raw', name + '.txt'), 'w') as fh:
        fh.write(f'BacDrop K. pneumoniae MGH66 untreated (GSM5456486)\n'
                 f'pool {X.shape[0]} cells >= {POOL_MIN_UMI} UMI; {len(gidx)} genes '
                 f'(top by mean); {N_DRAWS} draws/size; norm_sum {NORM_SUM}\n\n')
        fh.write(agg.to_string(float_format=lambda v: f'{v:.3f}'))
        fh.write('\n\nequivalence check vs get_eig_dist: ' + json.dumps(eq) + '\n')
    print(agg.to_string(float_format=lambda v: f'{v:.3f}'))

    log = dict(
        experiment='bacdrop_subsampling', timestamp=ts, reviewer='#5 comment 2.3',
        data=dict(file=os.path.relpath(DATA_FILE, _REPO_ROOT), geo='GSE180237',
                  sample='GSM5456486 MGH66_untreated_BacDrop', organism='K. pneumoniae MGH66',
                  n_barcodes_total=n_bc, pool_cells=int(X.shape[0]),
                  pool_median_umi=float(np.median(X.sum(1)))),
        params=dict(POOL_MIN_UMI=POOL_MIN_UMI, N_GENES=N_GENES, gene_selection='top mean of row-normalized expression over pool',
                    CELL_SIZES=CELL_SIZES, N_DRAWS=N_DRAWS, N_SCRAMBLES=N_SCRAMBLES,
                    NORM_SUM=NORM_SUM, DRAW_SEED=DRAW_SEED,
                    draw_seed_rule='DRAW_SEED + 1000*n + draw; same rng used for scrambles'),
        genes=[str(g) for g in genes[gidx]],
        equivalence_check=eq, summary=agg.reset_index().to_dict(orient='records'),
        draws=rows, runtime_s=time.time() - t0)
    with open(os.path.join(OUT_ROOT, 'logs', name + '.json'), 'w') as fh:
        json.dump(log, fh, indent=1, default=float)

    plot(df, agg, name, X.shape[0])


def plot(df, agg, name, pool_n):
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.4))
    ns = agg.index.values
    ax = axes[0]
    ax.scatter(df['n_requested'] * np.exp(np.random.default_rng(0).normal(0, .03, len(df))),
               df['gmp_cor'], s=10, color='0.6', zorder=1)
    ax.errorbar(ns, agg['gmp_cor_mean'], agg['gmp_cor_sd'], color='k', marker='o',
                ms=4, capsize=3, zorder=2)
    ax.set_xscale('log'); ax.set_xlabel('cells (n)'); ax.set_ylabel('GMP-Cor')
    ax.set_title('GMP-Cor (10 draws per n)')
    ax = axes[1]
    ax.plot(ns, agg['cv'], 'o-', color='k')
    ax.axhline(0.1, ls='--', color='0.5', lw=1)
    ax.set_xscale('log'); ax.set_xlabel('cells (n)'); ax.set_ylabel('CV across draws')
    ax.set_title('Draw-to-draw variability')
    ax = axes[2]
    ax.plot(ns, agg['lambda_max_mean'], 'o-', color='tab:blue', label='largest eigenvalue')
    ax.plot(ns, agg['threshold_mean'], 'o-', color='k', label='scrambled max (threshold)')
    ax.plot(ns, agg['mp_edge'], '--', color='0.5', label='MP edge $(1+\\sqrt{p/n})^2$')
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('cells (n)')
    ax.set_ylabel('eigenvalue'); ax.legend(fontsize=7, frameon=False)
    ax.set_title('Signal vs noise edge')
    for a in axes:
        a.spines[['top', 'right']].set_visible(False)
        a.set_xticks(ns); a.set_xticklabels([f'{n:g}' for n in ns], rotation=45, fontsize=7)
        a.minorticks_off()
    fig.suptitle(f'BacDrop K. pneumoniae MGH66 untreated: random draws from {pool_n} '
                 f'cells (>= {POOL_MIN_UMI} UMI), {N_GENES} genes', fontsize=9)
    fig.tight_layout()
    for ext in ('svg', 'png'):
        fig.savefig(os.path.join(OUT_ROOT, 'figures', f'{name}.{ext}'), dpi=200)


if __name__ == '__main__':
    main()
