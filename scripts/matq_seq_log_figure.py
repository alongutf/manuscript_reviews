"""Log-scale version of the MATQ-seq figure (Reviewer #5, comment 2.4).

Pipeline (post hoc, see matq_seq_technical_checks.py): sum normalisation, log1p at the median depth, regression of every
gene on log depth and number of detected genes, z-score, eigenvalues.
  A-D  eigenvalue CCDFs. Black: scrambled data (mean of 1000 scrambles). Orange: cell-quality null (mean spectrum of
       100 data sets that keep genes per cell and cells per gene). Blue: eigenvalues above the scrambled threshold.
  E    GMP-Cor of MATQ-seq (this run) and of the references (stored run CHECKS; median and range of 8 draws of 91 cells).
Outputs: results/matq_seq/{figures,raw,logs}/matq_seq_log_figure_<stamp>.*   Env rnaseq_correlations.
"""
import json
import os
from datetime import datetime
from multiprocessing import Pool

import matq_seq_gmp_cor as M
import matq_seq_technical_checks as C
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

CHECKS = "matq_seq_technical_checks_20261223_093904"
N_SCR, N_NULL, SEED = 1000, 100, 20261225
PH = {"EEP": "Early exponential", "MEP": "Mid-exponential", "LEP": "Late exponential", "ESP": "Early stationary"}
COL = {"MATQ-seq": "steelblue", "PETRI-seq": "skyblue", "Exponential": "#e8a45c", "Reg-Arrest": "#5a9e6f", "Dis-Arrest": "#c0504d"}


def phase(a):
    i, p = a
    rng = np.random.default_rng([SEED, i])
    k, meta, _ = M.load_matq()
    cnt = M.matq_matrix(k, meta, p, "primary")[0].values.astype(float)
    m = M.z(C.logres(cnt))
    r, w, _, _ = M.gmp(m, N_SCR, rng)
    scr = np.mean([M.spectrum(M.scramble(m, rng)) for _ in range(100)], axis=0)
    vals = [c[c > 0] for c in cnt.T]
    chain, spec, g = C.curveball(cnt > 0, rng, 4 * C.TRADES_PER_CELL * len(cnt)), [], []
    for _ in range(N_NULL):
        chain = C.curveball(chain, rng, C.TRADES_PER_CELL * len(cnt))
        x = np.zeros_like(cnt)
        for j, v in enumerate(vals):
            x[chain[:, j], j] = rng.permutation(v)
        q, wn, _, _ = M.gmp(M.z(C.logres(x)), 20, rng)
        spec.append(wn); g.append(q["gmp_cor"])
    r.update(phase=p, null_mean=float(np.mean(g)), null_q95=float(np.quantile(g, .95)), null_p=float((1 + (np.array(g) >= r["gmp_cor"]).sum()) / (1 + N_NULL)))
    return r, w, scr, np.mean(spec, axis=0)


def main():
    with Pool(4) as pool:
        res = pool.map(phase, enumerate(PH))
    chk = pd.read_csv(os.path.join(M.OUT, "raw", CHECKS + ".csv"))
    plt.rcParams.update({"font.size": 9, "svg.fonttype": "none", "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(10.5, 7.6)); gs = fig.add_gridspec(2, 1, height_ratios=[1, 1.3], hspace=0.38); top = gs[0].subgridspec(1, 4, wspace=0.28)
    xmax = 1.75 * max(r["lambda_max"] for r, *_ in res)
    for i, (r, w, s, n) in enumerate(res):
        ax = fig.add_subplot(top[i]); cc = lambda a: np.arange(len(a), 0, -1) / len(a)
        w, s, n = (np.sort(a[a > 1e-8]) for a in (w, s, n)); hi = w > r["threshold"]
        ax.plot(s, cc(s), color="black", lw=1.2); ax.plot(n, cc(n), color="darkorange", lw=1.2)
        ax.scatter(w[~hi], cc(w)[~hi], s=9, color="lightgray"); ax.scatter(w[hi], cc(w)[hi], s=16, color="steelblue", zorder=3)
        ax.axvline(r["threshold"], ls="--", lw=0.8, color="gray"); ax.set_yscale("log"); ax.set_xlim(0, xmax); ax.set_ylim(0.008, 1.3)
        ax.set_title(f"{PH[r['phase']]}\n{r['n_cells']} cells, {r['n_genes']} genes", fontsize=9); ax.set_xlabel("eigenvalue λ")
        ax.text(1.0, 0.97, f"GMP-Cor {r['gmp_cor']:.1f}\np = {r['p']:.3f}\ntop mode: {r['top_mode_cells']:.0f} cells", transform=ax.transAxes, fontsize=7.5, ha="right", va="top")
        if i == 0:
            ax.set_ylabel("fraction of eigenvalues ≥ λ")
        ax.text(-0.18, 1.12, "ABCD"[i], transform=ax.transAxes, fontweight="bold", fontsize=12)
    group = {a: c for a, _, c in M.REFERENCES}
    refs = sorted(group, key=lambda d: ["PETRI-seq", "Exponential", "Reg-Arrest", "Dis-Arrest"].index(group[d]))
    ax = fig.add_subplot(gs[1]); ys = np.arange(4 + len(refs))[::-1]
    rows = [(r["gmp_cor"], r["gmp_cor_wide"], None, "MATQ-seq", r) for r, *_ in res]
    for d in refs:
        q = chk[chk.dataset == d]
        rows.append((q.log_resid_gmp.median(), q.log_resid_wide.median(), (q.log_resid_gmp.min(), q.log_resid_gmp.max()), group[d], None))
    for y, (g, k, rng_, gr, r) in zip(ys, rows):
        c = COL[gr]; ax.barh(y, g, color="white", edgecolor=c, hatch="////", height=0.7); ax.barh(y, k, color=c, edgecolor=c, height=0.7)
        if rng_:
            ax.plot(rng_, [y, y], color="black", lw=1)
        else:
            ax.plot([r["null_mean"], r["null_q95"]], [y, y], color="darkorange", lw=1.5, zorder=4)
            ax.plot(r["null_mean"], y, "D", color="darkorange", ms=5, zorder=5); ax.plot(r["null_q95"], y, "|", color="darkorange", ms=9, mew=1.5, zorder=5)
    ax.set_yticks(ys, [f"{v} (MATQ-seq)" for v in PH.values()] + [d.replace("(ProBac)", "(ProBac-seq)").replace("(PETRI)", "(PETRI-seq)") for d in refs])
    ax.set_xlabel("GMP-Cor (log scale data, depth and detection regressed out)"); ax.text(-0.05, 1.04, "E", transform=ax.transAxes, fontweight="bold", fontsize=12)
    names = {"MATQ-seq": "MATQ-seq", "PETRI-seq": "PETRI-seq, exponential", "Exponential": "ProBac-seq, exponential", "Reg-Arrest": "ProBac-seq, Reg-Arrest", "Dis-Arrest": "ProBac-seq, Dis-Arrest"}
    ax.legend(handles=[Patch(color=COL[a], label=b) for a, b in names.items()] + [Patch(facecolor="white", edgecolor="gray", hatch="////", label="modes carried by few cells"),
              Line2D([], [], color="black", label="scrambled data (A–D)"), Line2D([], [], marker="D", ms=5, color="darkorange", label="cell-quality null (mean; tick: 95% quantile)")], fontsize=7.5, frameon=False, loc="upper right")
    ts = datetime.now().strftime("%Y%m%d_%H%M%S"); tag = f"matq_seq_log_figure_{ts}"
    for e in ("svg", "png"):
        fig.savefig(os.path.join(M.OUT, "figures", f"{tag}.{e}"), dpi=170, bbox_inches="tight")
    np.savez_compressed(os.path.join(M.OUT, "raw", tag + "_eigenvalues.npz"), **{f"{r['phase']}__{n}": a for r, *arr in res for n, a in zip(("eig", "eig_scr", "eig_null"), arr)})
    t = pd.DataFrame([r for r, *_ in res]); t.to_csv(os.path.join(M.OUT, "raw", tag + ".csv"), index=False)
    json.dump(dict(timestamp=ts, script="scripts/matq_seq_log_figure.py", post_hoc=True, references_from=CHECKS,
                   parameters=dict(n_scrambles=N_SCR, n_null=N_NULL, seed=SEED, trades_per_cell=C.TRADES_PER_CELL, detect_reads=M.DETECT_READS, min_cell_fraction=M.MIN_FRAC),
                   results=[r for r, *_ in res]), open(os.path.join(M.OUT, "logs", tag + ".json"), "w"), indent=1)
    print(t.set_index("phase").round(3).T.to_string(), "\n" + tag)


if __name__ == "__main__":
    main()
