"""PETRI-seq and MATQ-seq at the same matrix size and with the same processing (Reviewer #5, comment 2.4).

Feeds scripts/supplementary_figures/figure_s_platforms.py. MATQ-seq has 91-95 cells per growth phase, so PETRI-seq is
drawn down to 91 cells; every matrix has the 800 genes with the highest mean normalised expression.
  linear     manuscript pipeline (sum normalisation, z-score)
  log_resid  log1p at the median depth, then log depth and number of detected genes regressed out of every gene
PETRI-seq: N_DRAWS random draws of 91 cells, threshold = mean largest eigenvalue of N_SCR scrambles. Detection >= 1 UMI.
MATQ-seq : all cells; GMP-Cor and spectra are those of the stored run FIG800; here only the range over 10 single
           scrambles (error bar) and the detection rate per cell are added. Detection > 5 reads (authors' limit).
Cell-quality null for PETRI-seq: N_NULL curveball data sets for the first N_NULL_DRAWS draws (as in matq_seq_technical_checks).
Outputs: results/platform_comparison/{raw,logs}/platform_matched_gmp_cor_<stamp>.*   Env rnaseq_correlations.
"""
import json
import os
from datetime import datetime
from multiprocessing import Pool

import matq_seq_gmp_cor as M
import matq_seq_technical_checks as C
import numpy as np
import pandas as pd

FIG800 = "matq_seq_figure_800genes_20261223_095011"
PETRI = ["WT_1hr_20220331", "WT_1hr_20220527", "wt_1hr_20231016", "WT_stat_20220331", "t4_undil_WT_20210722"]
N_CELLS, N_TOP, N_DET, N_DRAWS, N_SCR, N_NULL, N_NULL_DRAWS, SEED = 91, 800, 2000, 20, 200, 40, 5, 20261228
OUT = os.path.join(M.REPO, "results", "platform_comparison")
SCALES = {"linear": lambda c, lim: M.normalise(c), "log_resid": C.logres}
G = {}


def init(g):
    G.update(g)


def top(x, n):
    return x[:, np.argsort(-M.normalise(x).mean(0))[:n]]


def job(a):
    name, d = a
    rng = np.random.default_rng([SEED, list(G).index(name), d])
    x, lim = G[name]
    if lim:                                               # MATQ-seq: spread over single scrambles
        c, out = top(x, N_TOP), []
        for s, f in SCALES.items():
            m = M.z(f(c, lim)); w = M.spectrum(m)
            out += [dict(dataset=name, platform="MATQ-seq", scale=s, draw=i, n_cells=len(c), n_genes=c.shape[1],
                         gmp_cor=np.clip(w - M.spectrum(M.scramble(m, rng))[-1], 0, None).sum()) for i in range(10)]
        return out
    c = top(x[rng.choice(len(x), N_CELLS, replace=False)], N_TOP)
    c = c[:, c.any(0)]; c = c[c.any(1)]
    out = []
    for s, f in SCALES.items():
        r = M.gmp(M.z(f(c, lim)), N_SCR, rng)[0]
        out.append(dict(dataset=name, platform="PETRI-seq", scale=s, draw=d, median_umi=np.median(c.sum(1)), **r))
    if d < N_NULL_DRAWS:
        chain, vals, nul = C.curveball(c > 0, rng, 4 * C.TRADES_PER_CELL * len(c)), [v[v > 0] for v in c.T], []
        for _ in range(N_NULL):
            chain = C.curveball(chain, rng, C.TRADES_PER_CELL * len(c))
            y = np.zeros_like(c)
            for j, v in enumerate(vals):
                y[chain[:, j], j] = rng.permutation(v)
            nul.append([C.value(f(y, lim), rng, 10)[0] for f in SCALES.values()])
        for o, n in zip(out, np.array(nul).T):
            o.update(null_mean=n.mean(), null_q95=np.quantile(n, .95), null_p=(1 + (n >= o["gmp_cor"]).sum()) / (1 + N_NULL))
    return out


if __name__ == "__main__":
    k, meta, _ = M.load_matq()
    g = {n: (pd.read_csv(os.path.join(M.REPO, "petri-seq_data", n + ".csv"), index_col=0).values.astype(float), 0) for n in PETRI}
    g.update({p: (k.loc[(meta.phase == p) & ~meta.outlier].values.astype(float), M.DETECT_READS) for p in M.PHASES})
    jobs = [(n, d) for d in range(N_DRAWS) for n in PETRI] + [(p, 0) for p in M.PHASES]
    with Pool(M.WORKERS, initializer=init, initargs=(g,)) as pool:
        df = pd.DataFrame(sum(pool.map(job, jobs, chunksize=1), []))
    det = pd.concat([pd.DataFrame(dict(phase=p, rate_top2000=(top(g[p][0], N_DET) > M.DETECT_READS).mean(1), rate_top2000_gt0=(top(g[p][0], N_DET) > 0).mean(1),
                                       rate_top800=(top(g[p][0], N_TOP) > M.DETECT_READS).mean(1), reads_top800=top(g[p][0], N_TOP).sum(1))) for p in M.PHASES])
    ts = datetime.now().strftime("%Y%m%d_%H%M%S"); tag = f"platform_matched_gmp_cor_{ts}"
    for s in ("raw", "logs"):
        os.makedirs(os.path.join(OUT, s), exist_ok=True)
    df.to_csv(os.path.join(OUT, "raw", tag + ".csv"), index=False)
    det.to_csv(os.path.join(OUT, "raw", tag + "_matq_detection.csv"), index=False)
    json.dump(dict(timestamp=ts, script="scripts/platform_matched_gmp_cor.py", matq_run=FIG800,
                   parameters=dict(n_cells=N_CELLS, n_genes=N_TOP, detection_genes=N_DET, draws=N_DRAWS, n_scrambles=N_SCR, n_null=N_NULL, null_draws=N_NULL_DRAWS,
                                   seed=SEED, detect_reads_matq=M.DETECT_READS, detect_umi_petri=1, trades_per_cell=C.TRADES_PER_CELL)),
              open(os.path.join(OUT, "logs", tag + ".json"), "w"), indent=1)
    q = df.groupby(["scale", "platform", "dataset"], sort=False)
    print(q.agg(n_cells=("n_cells", "median"), genes=("n_genes", "median"), med=("gmp_cor", "median"), lo=("gmp_cor", "min"), hi=("gmp_cor", "max"), umi=("median_umi", "median"),
                sig=("p", lambda s: (s < .05).mean()), top_cells=("top_mode_cells", "median"), null=("null_mean", "median"), q95=("null_q95", "median"), null_p=("null_p", "median")).round(2).to_string())
    print(det.groupby("phase", sort=False).median().round(3).to_string(), "\n" + tag)
