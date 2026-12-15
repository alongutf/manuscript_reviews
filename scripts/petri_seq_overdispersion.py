"""Is PETRI-seq 2024 overdispersed? (Reviewer #5, 2.4a follow-up)

The 2020 PETRI-seq data showed no overdispersion (median gene Fano factor ~1, i.e. Poisson).
If 2024 is the same, gene counts are consistent with pure sampling noise around a common
mean, which would leave little cell-to-cell co-variation for GMP-Cor to detect.

Per gene, on the exact 1000-cell matrices fed to GMP-Cor (seed-0 draw; manuscript matrices as
published), we compute:
  - raw Fano = var/mean of counts;
  - depth-corrected Fano: var / E[var under Poisson with cell-specific depth], where the
    expected Poisson variance of gene g is sum_c mu_gc / n + var_c(mu_gc), mu_gc = s_c * p_g
    (s_c = cell total over the panel, p_g = gene share). Removes the overdispersion that
    comes only from cells having different total counts.
Summaries: median over genes, fraction of genes > 1.5, and medians within mean-expression bins
(binning by mean counts per cell, shared across datasets).

Outputs: results/petri_seq/{raw,figures,logs}/petri_seq_overdispersion_<stamp>.*
Run from scripts/:  python petri_seq_overdispersion.py
"""
import json
import os
import sys
from datetime import datetime

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, REPO)
sys.path.insert(0, HERE)
import src.data_functions as data_func  # noqa: E402
import petri_seq_gmp_cor as p20  # noqa: E402
import petri_seq_2024_gmp_cor as p24  # noqa: E402
import petri_seq_vs_manuscript_diagnostics as dg  # noqa: E402

STAMP = datetime.now().strftime("%Y%m%d_%H%M%S")
TAG = "petri_seq_overdispersion_" + STAMP
OUT = os.path.join(REPO, "results", "petri_seq")
MANUSCRIPT = ["adam_matrix_filtered2.csv", "adam_matrix_filtered.csv", "sample_15b_filtered.csv",
              "VapC_biorep_t5B_filtered.csv", "sample_13b_filtered.csv", "sample_2b_filtered.csv",
              "sample_15a_filtered.csv", "sample_13a_filtered.csv", "SHX_biorep4A.csv"]
BINS = [0, 0.01, 0.03, 0.1, 0.3, 1, 3, 1e9]
SEED = 0


def fano_table(m):
    m = m[:, m.sum(0) > 0]
    mean, var = m.mean(0), m.var(0)
    s = m.sum(1)
    p = m.sum(0) / m.sum()
    mu = np.outer(s, p)
    exp_var = mu.mean(0) + mu.var(0)      # Poisson within cell + depth variation between cells
    return pd.DataFrame(dict(mean=mean, fano=var / mean, fano_depth=var / exp_var))


def summarize(t, label, kind):
    row = dict(label=label, kind=kind, genes=len(t),
               median_fano=t.fano.median(), median_fano_depth=t.fano_depth.median(),
               frac_fano_depth_gt1p5=(t.fano_depth > 1.5).mean(),
               umi_weighted_fano_depth=np.average(t.fano_depth, weights=t["mean"]))
    b = pd.cut(t["mean"], BINS)
    for iv, v in t.groupby(b, observed=False).fano_depth.median().items():
        row["fd_mean_%g-%g" % (iv.left, iv.right)] = v
    return row


def main():
    for d in ("figures", "raw", "logs"):
        os.makedirs(os.path.join(OUT, d), exist_ok=True)
    rows, tables = [], {}
    # PETRI-seq 2020 (as run: 1000 cells x Fano top-2000 operons, seed 0)
    Xm, feats, b, called = p20.load()
    for ph in p20.PHASES:
        mpool, genes, _, _ = p20.build_matrix(Xm, feats, b, called, ph)
        m, _ = p20.draw(mpool, genes, SEED)
        tables["PETRI 2020 " + ph] = fano_table(m)
        rows.append(summarize(tables["PETRI 2020 " + ph], "PETRI 2020 " + ph, "petri2020"))
    # PETRI-seq 2024: as-run panel and genes detected in >=5% of cells
    for pop in p24.POPS:
        mpool, genes = dg.petri_pool(pop)
        sel = dg.fano_top(mpool, genes, 2000)
        well = (mpool > 0).mean(0) >= dg.DETECT_MIN_FRAC
        for name, s in (("fano2000", sel), ("detected>=5%", well)):
            m, _ = p20.draw(mpool, s, SEED)
            lab = "PETRI 2024 %s %s" % (pop, name)
            tables[lab] = fano_table(m)
            rows.append(summarize(tables[lab], lab, "petri2024"))
    # manuscript matrices as published
    for f in MANUSCRIPT:
        m = data_func.read_from_csv(os.path.join(REPO, "data_for_paper", f)).get_filtered_matrix().m.astype(float)
        tables[f] = fano_table(m)
        rows.append(summarize(tables[f], f.replace(".csv", ""), "manuscript"))
    d = pd.DataFrame(rows)
    d.to_csv(os.path.join(OUT, "raw", TAG + "_summary.csv"), index=False)

    # figure: depth-corrected Fano vs mean, binned medians
    fig, ax = plt.subplots(1, 2, figsize=(13, 5.2), gridspec_kw=dict(width_ratios=[1, 1.35]))
    colors = dict(petri2020="gray", petri2024="#3182bd", manuscript="#de2d26")
    ms_cols = plt.cm.tab10(np.linspace(0, 1, 10))
    k_ms = 0
    for lab, t in tables.items():
        kind = d.loc[d.label.str.startswith(lab.replace(".csv", "")), "kind"].iloc[0]
        ls = "--" if "detected" in lab else "-"
        ax[0].scatter(t["mean"], t.fano_depth, s=2, alpha=0.15, color=colors[kind])
        g = t.groupby(pd.cut(t["mean"], BINS), observed=False)
        x, y, n = g["mean"].median().values, g.fano_depth.median().values, g.size().values
        ok = n >= 10
        if kind == "manuscript":
            c, lw = ms_cols[k_ms], 1.3
            k_ms += 1
        else:
            c, lw = colors[kind], 2.5
        ax[1].plot(x[ok], y[ok], marker="o", ms=3, color=c, lw=lw, ls=ls,
                   label=lab.replace(".csv", "").replace("_filtered", ""))
    for a in ax:
        a.set_xscale("log"); a.set_yscale("log")
        a.axhline(1, color="k", ls=":")
        a.set_xlabel("gene mean counts per cell", fontsize=9)
        a.set_ylabel("depth-corrected Fano (1 = Poisson)", fontsize=9)
        a.tick_params(labelsize=8)
    ax[0].set_title("all genes: gray PETRI-seq 2020, blue PETRI-seq 2024, red manuscript", fontsize=9)
    ax[1].set_title("median per expression bin (bins with >= 10 genes)", fontsize=9)
    ax[1].legend(fontsize=6.5, ncol=1, loc="center left", bbox_to_anchor=(1.01, 0.5))
    fig.tight_layout()
    for ext in ("svg", "png"):
        fig.savefig(os.path.join(OUT, "figures", TAG + "." + ext), dpi=200)
    with open(os.path.join(OUT, "logs", TAG + ".json"), "w") as fh:
        json.dump(dict(tag=TAG, seed=SEED, bins=BINS, manuscript=MANUSCRIPT, petri2024=list(p24.POPS),
                       detect_min_frac=dg.DETECT_MIN_FRAC, script=os.path.relpath(__file__, REPO)),
                  fh, indent=1)
    pd.set_option("display.width", 250)
    print(d.drop(columns="kind").round(2).to_string(index=False))


if __name__ == "__main__":
    main()
