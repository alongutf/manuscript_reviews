"""Figure for Reviewer #5, comment 2.4: GMP-Cor on MATQ-seq. Draws stored results only.

  A-D  eigenvalue CCDFs of the four growth phases, manuscript pipeline (linear, sum-normalised)
  E    GMP-Cor, manuscript pipeline, ~91 cells: MATQ-seq and references. Hatched: part from modes carried by
       fewer than 5% of the cells (minimum 5).
  F    GMP-Cor after log transform and regression on depth and number of detected genes. Diamonds: mean of 100
       null data sets that keep genes per cell and cells per gene; caps: their 95% quantile.
References: bar = median, whisker = range over random draws of 91 cells (20 draws in E, 8 in F).
Inputs: results/matq_seq/raw/<MAIN>*, <CHECKS>.csv   Outputs: results/matq_seq/figures/<MAIN>.{svg,png}
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(REPO, "results", "matq_seq")
MAIN, CHECKS = "matq_seq_gmp_cor_20261223_093741", "matq_seq_technical_checks_20261223_093904"
PH = {"EEP": "Early exponential", "MEP": "Mid-exponential", "LEP": "Late exponential", "ESP": "Early stationary"}
COL = {"MATQ-seq": "steelblue", "PETRI-seq": "skyblue", "Exponential": "#e8a45c", "Reg-Arrest": "#5a9e6f", "Dis-Arrest": "#c0504d"}
plt.rcParams.update({"font.size": 9, "svg.fonttype": "none", "axes.spines.top": False, "axes.spines.right": False})

main = pd.read_csv(os.path.join(OUT, "raw", MAIN + ".csv"))
chk = pd.read_csv(os.path.join(OUT, "raw", CHECKS + ".csv"))
eig = np.load(os.path.join(OUT, "raw", MAIN + "_eigenvalues.npz"))
prim = main[main.variant == "primary"].set_index("dataset")
group = main.drop_duplicates("dataset").set_index("dataset")["group"]
refs = [d for d in main.loc[main.kind == "reference", "dataset"].unique()]
refs = sorted(refs, key=lambda d: ["PETRI-seq", "Exponential", "Reg-Arrest", "Dis-Arrest"].index(group[d]))

fig = plt.figure(figsize=(10.5, 7.8))
gs = fig.add_gridspec(2, 1, height_ratios=[1, 1.35], hspace=0.38)
top, bot = gs[0].subgridspec(1, 4, wspace=0.28), gs[1].subgridspec(1, 2, wspace=0.2)
for i, (p, nm) in enumerate(PH.items()):
    ax = fig.add_subplot(top[i]); w, s, r = eig[f"{p}__eig"], eig[f"{p}__eig_scr"], prim.loc[p]
    w, s = np.sort(w[w > 1e-8]), np.sort(s[s > 1e-8])
    cc = lambda a: np.arange(len(a), 0, -1) / len(a)
    ax.plot(s, cc(s), color="black", lw=1.2)
    hi = w > r.threshold
    ax.scatter(w[~hi], cc(w)[~hi], s=9, color="lightgray"); ax.scatter(w[hi], cc(w)[hi], s=16, color="steelblue", zorder=3)
    ax.axvline(r.threshold, ls="--", lw=0.8, color="gray"); ax.set_yscale("log"); ax.set_xlim(0, 62); ax.set_ylim(0.008, 1.3)
    ax.set_title(f"{nm}\n{int(r.n_cells)} cells, {int(r.n_genes)} genes", fontsize=9); ax.set_xlabel("eigenvalue λ")
    ax.text(1.0, 0.97, f"GMP-Cor {r.gmp_cor:.1f}\np = {r.p:.3f}\ntop mode: {r.top_mode_cells:.1f} cells", transform=ax.transAxes, fontsize=7.5, ha="right", va="top")
    if i == 0: ax.set_ylabel("fraction of eigenvalues ≥ λ")
    ax.text(-0.18, 1.12, "ABCD"[i], transform=ax.transAxes, fontweight="bold", fontsize=12)

lab = [f"{v} (MATQ-seq)" for v in PH.values()] + [r.replace("(ProBac)", "(ProBac-seq)").replace("(PETRI)", "(PETRI-seq)") for r in refs]
names = list(PH) + refs; ys = np.arange(len(names))[::-1]
for j, (tot, wide, df) in enumerate((("gmp_cor", "gmp_cor_wide", main[(main.variant == "primary") | (main.kind == "reference")]), ("log_resid_gmp", "log_resid_wide", chk))):
    ax = fig.add_subplot(bot[j])
    for y, d in zip(ys, names):
        q = df[df.dataset == d]; m, k = q[tot].median(), q[wide].median(); c = COL[group[d]]
        ax.barh(y, m, color="white", edgecolor=c, hatch="////", height=0.7); ax.barh(y, k, color=c, edgecolor=c, height=0.7)
        if len(q) > 1: ax.plot([q[tot].min(), q[tot].max()], [y, y], color="black", lw=1)
        if j and d in PH:
            a, b = q.marginnull_log_resid_gmp_mean.iloc[0], q.marginnull_log_resid_gmp_q95.iloc[0]
            ax.plot([a, b], [y, y], color="black", lw=1.2, zorder=4); ax.plot(a, y, "D", color="black", ms=4, zorder=5); ax.plot(b, y, "|", color="black", ms=8, zorder=5)
    ax.set_yticks(ys, lab if j == 0 else [""] * len(ys)); ax.set_xlabel("GMP-Cor")
    ax.set_title(["Manuscript pipeline", "Log scale, depth and detection regressed out"][j], fontsize=9.5)
    ax.text(-0.05, 1.04, "EF"[j], transform=ax.transAxes, fontweight="bold", fontsize=12)
    if j == 0:
        ax.legend(handles=[Patch(color=COL[g], label=l) for g, l in (("MATQ-seq", "MATQ-seq"), ("PETRI-seq", "PETRI-seq, exponential"), ("Exponential", "ProBac-seq, exponential"), ("Reg-Arrest", "ProBac-seq, Reg-Arrest"), ("Dis-Arrest", "ProBac-seq, Dis-Arrest"))]
                  + [Patch(facecolor="white", edgecolor="gray", hatch="////", label="modes carried by few cells")], fontsize=7, frameon=False, loc="upper right")
    else:
        ax.legend(handles=[Line2D([], [], marker="D", color="black", ms=4, label="cell-quality null: mean, 95% quantile")], fontsize=7, frameon=False, loc="lower right")
os.makedirs(os.path.join(OUT, "figures"), exist_ok=True)
for e in ("svg", "png"):
    fig.savefig(os.path.join(OUT, "figures", f"{MAIN}.{e}"), dpi=170, bbox_inches="tight")
