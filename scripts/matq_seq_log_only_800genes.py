"""MATQ-seq GMP-Cor, log1p WITHOUT regressing out depth and detected genes, 800 genes per matrix. Post hoc.

Same cells, genes, scrambles and cell-quality null as matq_seq_figure_800genes.py; `log_resid` is recomputed as a check.
rho_*: |Spearman| between the leading cell-space mode and log depth / number of detected genes (800-gene panel, > 5 reads).
Feeds scripts/supplementary_figures/figure_s_platforms.py: also stores the spectra (`eig`, and `eig_scr`, the mean of 100
scrambles) and `gmp_reps`, GMP-Cor against each of 10 single scrambles (error bars).
Outputs: results/matq_seq/{raw,logs}/matq_seq_log_only_800genes_<stamp>.*   Env rnaseq_correlations.
"""
import json, os
from datetime import datetime
from multiprocessing import Pool
import matq_seq_gmp_cor as M
import matq_seq_technical_checks as C
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

N_TOP, N_SCR, N_NULL, NULL_SCR, SEED = 800, 1000, 100, 20, 20261228
PH = ("EEP", "MEP", "LEP", "ESP")


def logonly(c):
    return np.log1p(M.normalise(c) * np.median(c.sum(1)))


SCALES = {"log": logonly, "log_resid": C.logres}


def phase(a):
    i, p = a
    rng = np.random.default_rng([SEED, i])
    k, meta, _ = M.load_matq()
    x = k.loc[(meta.phase == p) & ~meta.outlier].values.astype(float)
    cnt = x[:, np.argsort(-M.normalise(x).mean(0))[:N_TOP]]
    vals = [c[c > 0] for c in cnt.T]
    chain, nul = C.curveball(cnt > 0, rng, 4 * C.TRADES_PER_CELL * len(cnt)), {s: [] for s in SCALES}
    for _ in range(N_NULL):
        chain = C.curveball(chain, rng, C.TRADES_PER_CELL * len(cnt))
        y = np.zeros_like(cnt)
        for j, v in enumerate(vals):
            y[chain[:, j], j] = rng.permutation(v)
        for s, f in SCALES.items():
            nul[s].append(M.gmp(M.z(f(y)), NULL_SCR, rng)[0]["gmp_cor"])
    rows = []
    for s, f in SCALES.items():
        m = M.z(f(cnt)); r = M.gmp(m, N_SCR, rng)[0]; n = np.array(nul[s])
        u = np.linalg.svd(m, full_matrices=False)[0][:, 0]
        r.update(phase=p, scale=s, null_mean=n.mean(), null_q95=np.quantile(n, .95), null_p=(1 + (n >= r["gmp_cor"]).sum()) / (1 + N_NULL),
                 rho_depth=abs(spearmanr(u, cnt.sum(1))[0]), rho_genes=abs(spearmanr(u, (cnt > M.DETECT_READS).sum(1))[0]))
        rows.append(r)
    m, arr = M.z(logonly(cnt)), {}                     # after the loop, so that the random stream above is unchanged
    arr["eig"] = w = M.spectrum(m)
    arr["eig_scr"] = np.mean([M.spectrum(M.scramble(m, rng)) for _ in range(100)], axis=0)
    arr["gmp_reps"] = np.array([np.clip(w - M.spectrum(M.scramble(m, rng))[-1], 0, None).sum() for _ in range(10)])
    return rows, arr


if __name__ == "__main__":
    with Pool(4) as pool:
        res = pool.map(phase, enumerate(PH))
    t = pd.DataFrame(sum((rows for rows, _ in res), []))
    ts = datetime.now().strftime("%Y%m%d_%H%M%S"); tag = f"matq_seq_log_only_800genes_{ts}"
    t.to_csv(os.path.join(M.OUT, "raw", tag + ".csv"), index=False)
    np.savez_compressed(os.path.join(M.OUT, "raw", tag + "_eigenvalues.npz"), **{f"{p}__{n}": a for p, (_, d) in zip(PH, res) for n, a in d.items()})
    json.dump(dict(timestamp=ts, script="scripts/matq_seq_log_only_800genes.py", post_hoc=True,
                   parameters=dict(n_genes=N_TOP, n_scrambles=N_SCR, n_null=N_NULL, null_scrambles=NULL_SCR, seed=SEED, trades_per_cell=C.TRADES_PER_CELL, detect_reads=M.DETECT_READS),
                   results=json.loads(t.to_json(orient="records"))), open(os.path.join(M.OUT, "logs", tag + ".json"), "w"), indent=1)
    print(t.set_index(["scale", "phase"]).round(3).T.to_string(), "\n" + tag)
    for p, (_, d) in zip(PH, res):
        print(p, "single-scramble range", d["gmp_reps"].min().round(2), d["gmp_reps"].max().round(2), "smallest non-zero eigenvalue", d["eig"][d["eig"] > 1e-9].min().round(2))
