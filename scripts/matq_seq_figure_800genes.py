"""MATQ-seq figure with 800 genes in every matrix (Reviewer #5, comment 2.4). GMP-Cor grows with gene number, so the
number is fixed: the 800 coding genes with the highest mean normalised expression in each matrix, no detection filter.

  A-D  eigenvalue CCDFs, MATQ-seq, log version (log1p at the median depth; log depth and number of detected genes
       regressed out of every gene). Black: scrambled data. Orange: cell-quality null (mean spectrum). Post hoc version.
  E    GMP-Cor, manuscript pipeline (linear, sum-normalised).    F  GMP-Cor, log version.
       Hatched: modes carried by fewer than 5% of the cells (minimum 5). Orange: cell-quality null, mean and 95% quantile.
Cell-quality null: 100 data sets that keep detected genes per cell and cells per gene within the 800 genes, each
gene's non-zero counts dealt at random; put through the same pipeline.
MATQ-seq: all 91-95 cells of a phase. References: stored run EQUAL (median and range of 12 draws of 91 cells).
Outputs: results/matq_seq/{figures,raw,logs}/matq_seq_figure_800genes_<stamp>.*   Env rnaseq_correlations.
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

EQUAL = "matq_seq_equal_genes_20261223_094707"
N_TOP, N_SCR, N_NULL, SEED = 800, 1000, 100, 20261227
PH = {"EEP": "Early exponential", "MEP": "Mid-exponential", "LEP": "Late exponential", "ESP": "Early stationary"}
COL = {"MATQ-seq": "steelblue", "PETRI-seq": "skyblue", "Exponential": "#e8a45c", "Reg-Arrest": "#5a9e6f", "Dis-Arrest": "#c0504d"}
SCALES = {"linear": M.normalise, "log_resid": C.logres}


def phase(a):
    i, p = a
    rng = np.random.default_rng([SEED, i])
    k, meta, _ = M.load_matq()
    x = k.loc[(meta.phase == p) & ~meta.outlier].values.astype(float)
    cnt = x[:, np.argsort(-M.normalise(x).mean(0))[:N_TOP]]
    vals = [c[c > 0] for c in cnt.T]
    chain, spec, nul = C.curveball(cnt > 0, rng, 4 * C.TRADES_PER_CELL * len(cnt)), [], {s: [] for s in SCALES}
    for _ in range(N_NULL):
        chain = C.curveball(chain, rng, C.TRADES_PER_CELL * len(cnt))
        y = np.zeros_like(cnt)
        for j, v in enumerate(vals):
            y[chain[:, j], j] = rng.permutation(v)
        for s, f in SCALES.items():
            q, w, _, _ = M.gmp(M.z(f(y)), 20, rng)
            nul[s].append((q["gmp_cor"], q["gmp_cor_wide"]))
            if s == "log_resid":
                spec.append(w)
    rows, arr = [], {}
    for s, f in SCALES.items():
        m = M.z(f(cnt)); r, w, _, _ = M.gmp(m, N_SCR, rng); n = np.array(nul[s])
        r.update(phase=p, scale=s, null_mean=n[:, 0].mean(), null_q95=np.quantile(n[:, 0], .95), null_p=(1 + (n[:, 0] >= r["gmp_cor"]).sum()) / (1 + N_NULL),
                 null_wide_q95=np.quantile(n[:, 1], .95), null_wide_p=(1 + (n[:, 1] >= r["gmp_cor_wide"]).sum()) / (1 + N_NULL))
        rows.append(r)
        if s == "log_resid":
            arr = dict(eig=w, eig_scr=np.mean([M.spectrum(M.scramble(m, rng)) for _ in range(100)], axis=0), eig_null=np.mean(spec, axis=0))
    return rows, arr


def main():
    with Pool(4) as pool:
        res = pool.map(phase, enumerate(PH))
    t = pd.DataFrame([r for rows, _ in res for r in rows])
    ref = pd.read_csv(os.path.join(M.OUT, "raw", EQUAL + ".csv")).query("panel == 'top800'")
    plt.rcParams.update({"font.size": 9, "svg.fonttype": "none", "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(10.5, 8.2)); gs = fig.add_gridspec(2, 1, height_ratios=[1, 1.35], hspace=0.38)
    top, bot = gs[0].subgridspec(1, 4, wspace=0.28), gs[1].subgridspec(1, 2, wspace=0.08)
    L = t[t.scale == "log_resid"].set_index("phase"); xmax = 1.8 * L.lambda_max.max()
    cc = lambda a: np.arange(len(a), 0, -1) / len(a)
    for i, (p, nm) in enumerate(PH.items()):
        ax, r = fig.add_subplot(top[i]), L.loc[p]
        w, s, n = (np.sort(res[i][1][q][res[i][1][q] > 1e-8]) for q in ("eig", "eig_scr", "eig_null")); hi = w > r.threshold
        ax.plot(s, cc(s), color="black", lw=1.2); ax.plot(n, cc(n), color="darkorange", lw=1.2)
        ax.scatter(w[~hi], cc(w)[~hi], s=9, color="lightgray"); ax.scatter(w[hi], cc(w)[hi], s=16, color="steelblue", zorder=3)
        ax.axvline(r.threshold, ls="--", lw=0.8, color="gray"); ax.set_yscale("log"); ax.set_xlim(0, xmax); ax.set_ylim(0.008, 1.3)
        ax.set_title(f"{nm}\n{int(r.n_cells)} cells, {int(r.n_genes)} genes", fontsize=9); ax.set_xlabel("eigenvalue λ")
        ax.text(1, 0.97, f"GMP-Cor {r.gmp_cor:.1f}\np = {r.p:.3f}\ntop mode: {r.top_mode_cells:.0f} cells", transform=ax.transAxes, fontsize=7.5, ha="right", va="top")
        if i == 0:
            ax.set_ylabel("fraction of eigenvalues ≥ λ")
        ax.text(-0.18, 1.12, "ABCD"[i], transform=ax.transAxes, fontweight="bold", fontsize=12)
    group = {a: c for a, _, c in M.REFERENCES}
    refs = sorted(group, key=lambda d: ["PETRI-seq", "Exponential", "Reg-Arrest", "Dis-Arrest"].index(group[d]))
    ys = np.arange(4 + len(refs))[::-1]
    lab = [f"{v} (MATQ-seq)" for v in PH.values()] + [d.replace("(ProBac)", "(ProBac-seq)").replace("(PETRI)", "(PETRI-seq)") for d in refs]
    share = None
    for j, s in enumerate(SCALES):
        ax = share = fig.add_subplot(bot[j], sharex=share)
        for y, d in zip(ys, list(PH) + refs):
            if d in PH:
                r = t[(t.phase == d) & (t.scale == s)].iloc[0]; g, k, c = r.gmp_cor, r.gmp_cor_wide, COL["MATQ-seq"]
            else:
                q = ref[(ref.dataset == d) & (ref.scale == s)]; g, k, c = q.gmp_cor.median(), q.gmp_cor_wide.median(), COL[group[d]]
            ax.barh(y, g, color="white", edgecolor=c, hatch="////", height=0.7); ax.barh(y, k, color=c, edgecolor=c, height=0.7)
            if d in PH:
                ax.plot([r.null_mean, r.null_q95], [y, y], color="darkorange", lw=1.5, zorder=4)
                ax.plot(r.null_mean, y, "D", color="darkorange", ms=4.5, zorder=5); ax.plot(r.null_q95, y, "|", color="darkorange", ms=9, mew=1.5, zorder=5)
            else:
                ax.plot([q.gmp_cor.min(), q.gmp_cor.max()], [y, y], color="black", lw=1)
        ax.set_yticks(ys, lab if j == 0 else [""] * len(ys)); ax.set_xlabel("GMP-Cor (800 genes)")
        ax.set_title(["Manuscript pipeline", "Log scale, depth and detection regressed out"][j], fontsize=9.5)
        ax.text(-0.04, 1.04, "EF"[j], transform=ax.transAxes, fontweight="bold", fontsize=12)
    names = {"MATQ-seq": "MATQ-seq", "PETRI-seq": "PETRI-seq, exponential", "Exponential": "ProBac-seq, exponential", "Reg-Arrest": "ProBac-seq, Reg-Arrest", "Dis-Arrest": "ProBac-seq, Dis-Arrest"}
    fig.legend(handles=[Patch(color=COL[a], label=b) for a, b in names.items()] + [Patch(facecolor="white", edgecolor="gray", hatch="////", label="modes carried by few cells"),
               Line2D([], [], color="black", label="scrambled data (A–D)"), Line2D([], [], marker="D", ms=4.5, color="darkorange", label="cell-quality null (tick: 95%)")],
               fontsize=8, frameon=False, loc="upper center", bbox_to_anchor=(0.5, 0.055), ncol=4)
    ts = datetime.now().strftime("%Y%m%d_%H%M%S"); tag = f"matq_seq_figure_800genes_{ts}"
    for e in ("svg", "png"):
        fig.savefig(os.path.join(M.OUT, "figures", f"{tag}.{e}"), dpi=170, bbox_inches="tight")
    t.to_csv(os.path.join(M.OUT, "raw", tag + ".csv"), index=False)
    np.savez_compressed(os.path.join(M.OUT, "raw", tag + "_eigenvalues.npz"), **{f"{p}__{n}": a for p, (_, d) in zip(PH, res) for n, a in d.items()})
    json.dump(dict(timestamp=ts, script="scripts/matq_seq_figure_800genes.py", post_hoc=True, references_from=EQUAL,
                   parameters=dict(n_genes=N_TOP, n_scrambles=N_SCR, n_null=N_NULL, null_scrambles=20, seed=SEED, trades_per_cell=C.TRADES_PER_CELL, detect_reads=M.DETECT_READS),
                   results=json.loads(t.to_json(orient="records"))), open(os.path.join(M.OUT, "logs", tag + ".json"), "w"), indent=1)
    print(t.set_index(["scale", "phase"])[["n_cells", "n_genes", "gmp_cor", "gmp_cor_wide", "n_modes", "p", "top_mode_cells", "null_mean", "null_q95", "null_p", "null_wide_q95", "null_wide_p"]].round(3).T.to_string(), "\n" + tag)


if __name__ == "__main__":
    main()
