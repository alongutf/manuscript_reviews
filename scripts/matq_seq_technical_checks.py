"""Is the MATQ-seq correlation signal more than a cell-quality effect? Post hoc checks for matq_seq_gmp_cor.py.

These checks were added AFTER seeing the primary result (leading modes carried by 1-7 cells; a much larger,
population-wide signal after log or rank transform). Cells that captured more RNA detect more genes at once, which
correlates all genes. Every dataset is analysed with the primary cells and genes (references: 91 cells, >=5% detection).

  linear / log          GMP-Cor as in the pipeline, without / with log1p at the median depth
  *_resid               each gene regressed on log depth and number of detected genes of the cell first
  codetect              detected / not detected matrix; null = curveball randomisation that keeps the number of genes
                        of every cell AND the number of cells of every gene (so cell quality is in the null)
  rho_depth, rho_genes  |Spearman| of the leading log mode with depth and with number of detected genes
  neighbours            mean residual log correlation of adjacent genes (table order = genome order; operons) minus
                        genes 50 positions apart; z against random pairings. MATQ-seq only.

  marginnull_*          null data sets put through the whole pipeline: the non-zero pattern is curveball-randomised (genes per
                        cell and cells per gene kept) and every gene's non-zero counts are dealt at random to its new cells.
                        GMP-Cor of these data is the signal that cell quality alone can produce. MATQ-seq only.
  log_resid_set         log_resid with library-set means also removed, scrambled within set
  log_resid_loso_*      log_resid, smallest / largest value when one library set is left out
  log_resid_thin        log_resid after thinning all cells to the 10% depth quantile (mean of 5)

Outputs: results/matq_seq/{raw,logs}/matq_seq_technical_checks_<stamp>.*
Run from any directory, env rnaseq_correlations:  python matq_seq_technical_checks.py
"""
import json
import os
import time
from datetime import datetime
from multiprocessing import Pool

import matq_seq_gmp_cor as M          # sets one BLAS thread per process
import numpy as np
import pandas as pd

N_PERM, N_CURVE, N_REF_DRAWS, SEED = 200, 100, 8, 20261224
TRADES_PER_CELL = 5


def residual(m, depth, ngenes):
    a = np.column_stack([np.ones(len(m)), np.log(depth), ngenes])
    a[:, 1:] = (a[:, 1:] - a[:, 1:].mean(0)) / a[:, 1:].std(0)
    return m - a @ np.linalg.lstsq(a, m, rcond=None)[0]


def curveball(b, rng, trades):
    b = b.copy()
    for _ in range(trades):
        i, j = rng.choice(len(b), 2, replace=False)
        d = np.flatnonzero(b[i] != b[j])
        new = np.zeros(d.size, bool)
        new[rng.permutation(d.size)[:int(b[i, d].sum())]] = True
        b[i, d], b[j, d] = new, ~new
    return b


def analyse(cnt, detected, rng, neighbours):
    depth, ng = cnt.sum(1), detected.sum(1)
    lin = M.normalise(cnt)
    log = np.log1p(lin * np.median(depth))
    out, extra = {"n_cells": len(cnt), "n_genes": cnt.shape[1]}, {}
    for nm, m in (("linear", lin), ("linear_resid", residual(lin, depth, ng)), ("log", log), ("log_resid", residual(log, depth, ng))):
        r, w, v, _ = M.gmp(M.z(m), N_PERM, rng)
        out.update({f"{nm}_gmp": r["gmp_cor"], f"{nm}_wide": r["gmp_cor_wide"], f"{nm}_p": r["p"], f"{nm}_cells": r["top_mode_cells"]})
        if nm == "log":
            c = lambda a: abs(pd.Series(v[:, -1]).corr(pd.Series(a), method="spearman"))
            out["rho_depth"], out["rho_genes"] = c(depth), c(ng)
    b = detected[:, detected.any(0) & ~detected.all(0)]
    w = M.spectrum(M.z(b.astype(float)))
    free = np.mean([M.spectrum(M.scramble(M.z(b.astype(float)), rng))[-1] for _ in range(N_CURVE)])
    chain = curveball(b, rng, 4 * TRADES_PER_CELL * len(b))
    mx = []
    for _ in range(N_CURVE):
        chain = curveball(chain, rng, TRADES_PER_CELL * len(b))
        mx.append(M.spectrum(M.z(chain.astype(float)))[-1])
    mx = np.array(mx)
    out.update(codetect_gmp_simple_null=np.clip(w - free, 0, None).sum(), codetect_lmax=w[-1], codetect_null_lmax=mx.mean(),
               codetect_gmp=np.clip(w - mx.mean(), 0, None).sum(), codetect_p=(1 + (mx >= w[-1]).sum()) / (1 + N_CURVE))
    if neighbours is not None:
        y = M.z(residual(log, depth, ng)); y = M.z(y)
        order = np.argsort(neighbours); pos = np.asarray(neighbours)[order]; y = y[:, order]
        adj = np.flatnonzero(np.diff(pos) == 1)
        far = np.arange(len(pos) - 50)
        ra, rf = (y[:, adj] * y[:, adj + 1]).mean(0), (y[:, far] * y[:, far + 50]).mean(0)
        nul = np.array([(y[:, adj] * y[:, rng.permutation(len(pos))[:adj.size]]).mean() for _ in range(500)])
        out.update(n_neighbour_pairs=int(adj.size), r_neighbours=ra.mean(), r_far=rf.mean(), neighbour_z=(ra.mean() - nul.mean()) / nul.std())
    return out


def logres(cnt, lim=M.DETECT_READS):
    d = cnt.sum(1)
    return residual(np.log1p(M.normalise(cnt) * np.median(d)), d, (cnt > lim).sum(1))


def value(m, rng, n_perm=20, sets=None):
    r = M.gmp(M.z(m), n_perm, rng, sets)[0]
    return r["gmp_cor"], r["gmp_cor_wide"]


def matq_only(cnt, sets, rng):
    out = {}
    obs = dict(linear=value(M.normalise(cnt), rng, 100), log_resid=value(logres(cnt), rng, 100))
    chain, nul = curveball(cnt > 0, rng, 4 * TRADES_PER_CELL * len(cnt)), {"linear": [], "log_resid": []}
    vals = [c[c > 0] for c in cnt.T]
    for _ in range(N_CURVE):
        chain = curveball(chain, rng, TRADES_PER_CELL * len(cnt))
        x = np.zeros_like(cnt)
        for g, v in enumerate(vals):
            x[chain[:, g], g] = rng.permutation(v)
        nul["linear"].append(value(M.normalise(x), rng)); nul["log_resid"].append(value(logres(x), rng))
    for nm in nul:
        a = np.array(nul[nm])
        for i, w in enumerate(("gmp", "wide")):
            out[f"marginnull_{nm}_{w}_obs"], out[f"marginnull_{nm}_{w}_mean"] = obs[nm][i], a[:, i].mean()
            out[f"marginnull_{nm}_{w}_q95"] = np.quantile(a[:, i], .95)
            out[f"marginnull_{nm}_{w}_p"] = (1 + (a[:, i] >= obs[nm][i]).sum()) / (1 + N_CURVE)
    y = logres(cnt)
    for s in np.unique(sets):
        y[sets == s] -= y[sets == s].mean(0)
    out["log_resid_set_gmp"], out["log_resid_set_wide"] = value(y, rng, 100, sets)
    lo = []
    for s in np.unique(sets):
        c = cnt[sets != s]; c = c[:, (c > M.DETECT_READS).mean(0) >= M.MIN_FRAC]; lo.append(value(logres(c), rng, 100)[0])
    out["log_resid_loso_min"], out["log_resid_loso_max"] = min(lo), max(lo)
    th = []
    for _ in range(5):
        c = M.drop_empty(M.thin(cnt.astype(int), int(np.quantile(cnt.sum(1), .1)), rng))
        th.append(value(logres(c, 0), rng, 50)[0])
    out["log_resid_thin"] = np.mean(th)
    return out


G = {}


def init(g):
    G.update(g)


def job(j):
    kind, name, seed = j
    rng = np.random.default_rng([SEED, seed])
    if kind == "matq":
        x, sets = M.matq_matrix(G["k"], G["meta"], name, "primary")
        pos = G["k"].columns.get_indexer(x.columns)
        cnt = x.values.astype(float)
        return dict(dataset=name, draw=0, **analyse(cnt, cnt > M.DETECT_READS, rng, G["genome_pos"][pos]), **matq_only(cnt, sets, rng))
    x = G["ref"][name]
    cnt = x[rng.choice(len(x), G["n_ref"], replace=False)]
    cnt = cnt[:, (cnt > 0).mean(0) >= M.MIN_FRAC]
    cnt = cnt[cnt.sum(1) > 0]
    return dict(dataset=name, draw=seed, **analyse(cnt, cnt > 0, rng, None))


def main():
    t0, ts = time.time(), datetime.now().strftime("%Y%m%d_%H%M%S")
    k, meta, _ = M.load_matq()
    order = pd.read_csv(M.COUNTS, sep="\t", usecols=[0]).iloc[:, 0]
    gp = pd.Series(range(len(order)), index=order).loc[k.columns].values       # position including non-coding features
    ref = {}
    for lab, f, _ in M.REFERENCES:
        d = pd.read_csv(os.path.join(M.REPO, f), index_col=0)
        ref[lab] = (d.drop(columns=M.EXPIRA_DROP) if "Expira" in f else d).values.astype(float)
    g = dict(k=k, meta=meta, ref=ref, genome_pos=gp, n_ref=int(meta[~meta.outlier].groupby("phase").size().min()))
    jobs = [("matq", p, i) for i, p in enumerate(M.PHASES)] + [("ref", lab, 100 + i) for lab in ref for i in range(N_REF_DRAWS)]
    with Pool(M.WORKERS, initializer=init, initargs=(g,)) as pool:
        df = pd.DataFrame(pool.map(job, jobs, chunksize=1))
    tag = f"matq_seq_technical_checks_{ts}"
    df.to_csv(os.path.join(M.OUT, "raw", tag + ".csv"), index=False)
    s = df.drop(columns="draw").groupby("dataset", sort=False).median().round(3)
    txt = f"MATQ-seq technical checks, run {ts} (references: median of {N_REF_DRAWS} draws)\n" + s.T.to_string() + "\n"
    open(os.path.join(M.OUT, "raw", tag + ".txt"), "w").write(txt)
    json.dump(dict(timestamp=ts, script="scripts/matq_seq_technical_checks.py", post_hoc=True, runtime_s=round(time.time() - t0, 1),
                   parameters=dict(n_perm=N_PERM, n_curveball=N_CURVE, trades_per_cell=TRADES_PER_CELL, reference_draws=N_REF_DRAWS,
                                   reference_cells=g["n_ref"], seed=SEED, detect_reads=M.DETECT_READS, min_cell_fraction=M.MIN_FRAC),
                   results=json.loads(df.to_json(orient="records"))), open(os.path.join(M.OUT, "logs", tag + ".json"), "w"), indent=1)
    print(txt, f"runtime {time.time() - t0:.0f}s", tag)


if __name__ == "__main__":
    main()
