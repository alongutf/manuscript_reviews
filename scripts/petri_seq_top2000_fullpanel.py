"""GMP-Cor on PETRI-seq with the top 2000 cells and the full gene panel (Reviewer #5, 2.4a).

Variant requested 2026-12-15: instead of 1000 random cells x Fano top-2000 features, use
  - cells: the 2000 cells with the most mRNA UMIs in each population (deterministic), after
    the population's own cell call;
  - features: the full panel, i.e. every feature detected in those cells (no Fano selection;
    get_eig_dist drops all-zero features).
Populations:
  - PETRI-seq 2020 Exp. 2.01 (GSE141018): exponential and stationary, operon features;
    cell call as in petri_seq_gmp_cor.py (>=90% E. coli, >128 total UMIs, >=15 mRNA UMIs).
  - PETRI-seq 2024 (GSE229435): WT_1hr_20220331 and WT_1hr_20220527, gene features;
    cell call 9 < mRNA UMIs < 1000 (Blattman 2024).
rRNA (and, for 2020, antisense and S. aureus features) excluded as before.
GMP-Cor: get_eig_dist(norm='sum', norm_sum=1), threshold = max of the mean of 10 scrambles.
The cell set is fixed, so get_eig_dist is repeated N_REPEATS times to show scramble noise.
No permutation test. Depth not matched.

Outputs: results/petri_seq/{figures,raw,logs}/petri_seq_top2000_fullpanel_<stamp>.*
Run from scripts/:  python petri_seq_top2000_fullpanel.py
"""
import json
import os
import sys
import time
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
import petri_seq_gmp_cor as p20  # noqa: E402
import petri_seq_2024_gmp_cor as p24  # noqa: E402

STAMP = datetime.now().strftime("%Y%m%d_%H%M%S")
TAG = "petri_seq_top2000_fullpanel_" + STAMP
OUT = os.path.join(REPO, "results", "petri_seq")
N_CELLS = 2000
N_REPEATS = 5
PARAMS = dict(n_cells=N_CELLS, cell_ranking="mRNA UMIs per cell (descending), after cell call",
              features="all features detected in the selected cells (no dispersion selection)",
              n_repeats_get_eig_dist=N_REPEATS, norm_method="sum", norm_sum=1, log=False,
              cell_call_2020="ecoli_frac>=0.9, ecoli_total>128, ecoli_mrna>=15",
              cell_call_2024="9 < mRNA UMIs < 1000", permutation_test=False, depth_matched=False)


def top_cells(X, mrna, eligible):
    idx = np.where(eligible)[0]
    idx = idx[np.argsort(-mrna[idx], kind="stable")[:N_CELLS]]
    m = X[idx].toarray().astype(float)
    return m[:, m.sum(0) > 0], mrna[idx]


def datasets():
    Xm, feats, b, called = p20.load()
    for ph in p20.PHASES:
        yield "PETRI 2020 %s (operons)" % ph, *top_cells(Xm, b.ecoli_mrna.values,
                                                          called & (b.phase == ph).values)
    for pop in p24.POPS:
        X, genes, bcs, rrna = p24.load(pop)
        mrna = np.asarray(X.sum(1)).ravel()
        yield "PETRI 2024 %s (genes)" % pop, *top_cells(X, mrna, (mrna > 9) & (mrna < 1000))


def main():
    for d in ("figures", "raw", "logs"):
        os.makedirs(os.path.join(OUT, d), exist_ok=True)
    t0 = time.time()
    rows, spectra = [], {}
    for label, m, mrna in datasets():
        det = (m > 0).sum(0)
        info = dict(label=label, cells=m.shape[0], features=m.shape[1],
                    min_mrna_umis=float(mrna.min()), median_mrna_umis=float(np.median(mrna)),
                    nonzero=float((m > 0).mean()), features_in_1_cell=int((det == 1).sum()),
                    features_in_le3_cells=int((det <= 3).sum()))
        for rep in range(N_REPEATS):
            g, pcs, pcs1 = p20.gmp_cor(m)
            if rep == 0:
                g.update(p20.mode_localisation(m, g["lambda_max_scr"]))
                g.pop("top6_lambda"); top6 = g.pop("top6_cell_pr")
                spectra[label] = (pcs, pcs1)
            rows.append(dict(**info, repeat=rep, **g, gmp_cor_per_feature=g["gmp_cor"] / g["p_kept"],
                             **({"top6_cell_pr": json.dumps([round(x, 1) for x in top6])} if rep == 0 else {})))
            print(label, rep, "GMP-Cor %.2f  n_above %d  lmax %.2f  lscr %.2f" % (
                g["gmp_cor"], g["n_above"], g["lambda_max"], g["lambda_max_scr"]), flush=True)
        print(info, "top6 cell PR", [round(x, 1) for x in top6], flush=True)
    d = pd.DataFrame(rows)
    summ = d.groupby("label", sort=False).agg(
        cells=("cells", "first"), features=("features", "first"), p_kept=("p_kept", "first"),
        min_mrna_umis=("min_mrna_umis", "first"), median_mrna_umis=("median_mrna_umis", "first"),
        nonzero=("nonzero", "first"), features_in_le3_cells=("features_in_le3_cells", "first"),
        gmp_cor_median=("gmp_cor", "median"), gmp_cor_min=("gmp_cor", "min"), gmp_cor_max=("gmp_cor", "max"),
        gmp_cor_per_feature_median=("gmp_cor_per_feature", "median"),
        n_above_min=("n_above", "min"), n_above_max=("n_above", "max"),
        lambda_max=("lambda_max", "first"), lambda_max_scr_median=("lambda_max_scr", "median"),
        top_mode_cell_pr=("top_mode_cell_pr", "first"),
        max_cell_pr_above_thr=("max_cell_pr_above_thr", "first"),
        top6_cell_pr=("top6_cell_pr", "first"))

    fig, ax = plt.subplots(1, len(spectra), figsize=(4.6 * len(spectra), 4.4))
    for a, (label, (pcs, pcs1)) in zip(ax, spectra.items()):
        r = summ.loc[label]
        p20.PARAMS["n_cells"], p20.PARAMS["n_genes"] = int(r.cells), int(r.p_kept)  # MP edge, alpha=p/n
        p20.plot_ccdf(a, pcs, pcs1, "%s\n%d cells x %d features; GMP-Cor %.2f (%.2f-%.2f)" % (
            label, r.cells, r.p_kept, r.gmp_cor_median, r.gmp_cor_min, r.gmp_cor_max))
        a.title.set_fontsize(8)
    fig.suptitle("PETRI-seq: top %d cells by mRNA UMIs, full feature panel (no permutation test)"
                 % N_CELLS, fontsize=10)
    fig.tight_layout()
    for ext in ("svg", "png"):
        fig.savefig(os.path.join(OUT, "figures", TAG + "." + ext), dpi=200)
    d.to_csv(os.path.join(OUT, "raw", TAG + "_rows.csv"), index=False)
    summ.to_csv(os.path.join(OUT, "raw", TAG + "_summary.csv"))
    np.savez(os.path.join(OUT, "raw", TAG + "_spectra.npz"),
             **{k.split(" (")[0].replace(" ", "_"): np.vstack(v) for k, v in spectra.items()})
    with open(os.path.join(OUT, "logs", TAG + ".json"), "w") as fh:
        json.dump(dict(tag=TAG, params=PARAMS, rows=rows, runtime_s=time.time() - t0,
                       script=os.path.relpath(__file__, REPO)), fh, indent=1, default=float)
    pd.set_option("display.width", 250)
    print(summ.T.to_string())
    print("runtime %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
