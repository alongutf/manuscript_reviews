"""Export the filtered MATQ-seq matrices of figure_s_platforms.py (G-K) to matq-seq_data/ and validate GMP-Cor from the files.

Export: raw read counts, cells x genes; the authors' outlier cells removed, coding genes only, the 800 genes with the
highest mean normalised expression in each growth phase (as in matq_seq_log_only_800genes.py), genes in genome-table order.
Validation reads the written CSVs and uses src.analysis_functions.get_eig_dist, not the code that made the figure values:
  get_eig_dist(m, norm=True, norm_method="sum", norm_sum=<median reads per cell>, log=True)
  1. eigenvalues equal the stored figure spectrum (tolerance 1e-6)
  2. GMP-Cor with the stored threshold equals the stored value (tolerance 1e-6)
  3. GMP-Cor with a new threshold: N_SEEDS seeds x 10 scrambles; range of the N_SEEDS values and value at the mean threshold
     (tolerance TOL, since scrambles are random)
norm_sum matters: with the default norm_sum=1 the values are so small that log(x + 1) is nearly linear (gmp_cor_norm_sum_1).
Outputs: matq-seq_data/{<phase>.csv,datasets.csv}, results/matq_seq/{raw,logs}/matq_seq_export_validation_<stamp>.*
"""
import contextlib, io, json, os, sys
from datetime import datetime
from multiprocessing import Pool
import matq_seq_gmp_cor as M
import numpy as np
import pandas as pd
sys.path.insert(0, M.REPO)
import src.analysis_functions as af

RUN = "matq_seq_log_only_800genes_20261223_100738"
DEST = os.path.join(M.REPO, "matq-seq_data")
N_TOP, N_SEEDS, TOL = 800, 100, 0.5
PH = {"EEP": ("early_exponential", 0.1), "MEP": ("mid_exponential", 0.3), "LEP": ("late_exponential", 1.0), "ESP": ("early_stationary", 2.0)}
fname = lambda p: f"{p}_{PH[p][0]}.csv"


def export():
    os.makedirs(DEST, exist_ok=True)
    k, meta, _ = M.load_matq()
    for p in PH:
        x = k.loc[(meta.phase == p) & ~meta.outlier]
        top = np.sort(np.argsort(-M.normalise(x.values.astype(float)).mean(0))[:N_TOP])
        x = x.iloc[:, top]
        assert x.columns.is_unique and x.index.is_unique and (x.values == x.values.astype(int)).all()
        x = x.astype(int); x.index.name = None; x.columns.name = None
        x.to_csv(os.path.join(DEST, fname(p)))


def eig(m, seed, **kw):
    np.random.seed(seed)
    with contextlib.redirect_stdout(io.StringIO()):
        w, s, nz = af.get_eig_dist(m.copy(), norm=True, norm_method="sum", **kw)
    return w, s.max(), nz


def validate(p):
    d = pd.read_csv(os.path.join(DEST, fname(p)), index_col=0); m = d.values.astype(float)
    ref = pd.read_csv(os.path.join(M.OUT, "raw", RUN + ".csv")).query("scale == 'log' and phase == @p").iloc[0]
    stored = np.sort(np.load(os.path.join(M.OUT, "raw", RUN + "_eigenvalues.npz"))[p + "__eig"])
    med = float(np.median(m.sum(1))); thr = []
    for s in range(N_SEEDS):
        w, t, nz = eig(m, s, norm_sum=med, log=True); thr.append(t)
    g = lambda t: float(np.clip(w - t, 0, None).sum())
    val = [g(t) for t in thr]; w = np.sort(w)
    w1, t1, _ = eig(m, 0, norm_sum=1, log=True); w0, t0, _ = eig(m, 0, norm_sum=1)
    r = dict(file=fname(p), platform="MATQ-seq", condition=f"Salmonella SL1344, {PH[p][0].replace('_', ' ')} (OD {PH[p][1]})", cells=m.shape[0], genes=m.shape[1],
             median_panel_reads_per_cell=med, nonzero_pct=round(100 * nz, 2), figure_gmp_cor=ref.gmp_cor, max_eigenvalue_diff=float(np.abs(w[-len(stored):] - stored).max()),
             gmp_cor_stored_threshold=g(ref.threshold), figure_threshold=ref.threshold, new_threshold=float(np.mean(thr)), gmp_cor_new=g(np.mean(thr)),
             gmp_cor_new_min=min(val), gmp_cor_new_max=max(val), gmp_cor_norm_sum_1=float(np.clip(w1 - t1, 0, None).sum()), gmp_cor_no_log=float(np.clip(w0 - t0, 0, None).sum()))
    r["match"] = bool(r["max_eigenvalue_diff"] < 1e-6 and abs(r["gmp_cor_stored_threshold"] - ref.gmp_cor) < 1e-6 and abs(r["gmp_cor_new"] - ref.gmp_cor) < TOL)
    return r


if __name__ == "__main__":
    export()
    with Pool(4) as pool:
        t = pd.DataFrame(pool.map(validate, PH))
    ts = datetime.now().strftime("%Y%m%d_%H%M%S"); tag = f"matq_seq_export_validation_{ts}"
    t.to_csv(os.path.join(M.OUT, "raw", tag + ".csv"), index=False)
    t[["file", "platform", "condition", "cells", "genes", "median_panel_reads_per_cell", "nonzero_pct", "gmp_cor_new", "figure_gmp_cor", "match"]].round(3).to_csv(os.path.join(DEST, "datasets.csv"), index=False)
    json.dump(dict(timestamp=ts, script="scripts/matq_seq_export_matrices.py", figure_run=RUN, parameters=dict(n_genes=N_TOP, n_seeds=N_SEEDS, scrambles_per_seed=10, tolerance=TOL,
              detect_reads_outlier_rule=M.DETECT_READS), results=json.loads(t.to_json(orient="records"))), open(os.path.join(M.OUT, "logs", tag + ".json"), "w"), indent=1)
    pd.set_option("display.float_format", "{:.6g}".format); print(t.drop(columns=["platform", "condition"]).T.to_string(), "\n" + tag)
    assert t.match.all(), "validation failed"
