"""Why does PETRI-seq 2024 WT_1hr give GMP-Cor ~0.5 while our exponential datasets, at the
same per-cell depth, give 13-21? Reviewer #5, 2.4a follow-up.

Depth is NOT the explanation (adam_matrix_filtered2: 347 UMIs/cell, 10.5% non-zero;
PETRI-seq WT_1hr_20220331 panel: 336 UMIs/cell, 9.9% non-zero). Controls:
  A. Code path: run the PETRI-seq functions (petri_seq_gmp_cor.gmp_cor / mode_localisation)
     on the manuscript's exponential matrices, as published (no re-selection).
  B. Gene-detection structure: how many genes are detected in few cells, how concentrated
     the counts are, for each matrix.
  C. Shared panel: PETRI-seq restricted to the genes of adam_matrix_filtered2's panel.
  D. Well-detected panel: PETRI-seq restricted to genes detected in >= 5% of pool cells,
     then top-2000 (or all, if fewer) by Fano.
Each PETRI-seq variant: 10 draws of 1000 cells from the WT_1hr_20220331 / 20220527 pools.

Outputs: results/petri_seq/{raw,logs}/petri_seq_vs_manuscript_diagnostics_<stamp>.*
Run from scripts/:  python petri_seq_vs_manuscript_diagnostics.py
"""
import json
import os
import sys
from datetime import datetime

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, REPO)
sys.path.insert(0, HERE)
import src.data_functions as data_func  # noqa: E402
import petri_seq_gmp_cor as p20  # noqa: E402
import petri_seq_2024_gmp_cor as p24  # noqa: E402

STAMP = datetime.now().strftime("%Y%m%d_%H%M%S")
TAG = "petri_seq_vs_manuscript_diagnostics_" + STAMP
OUT = os.path.join(REPO, "results", "petri_seq")
MANUSCRIPT = ["adam_matrix_filtered2.csv", "adam_matrix_filtered.csv", "sample_15b_filtered.csv",
              "VapC_biorep_t5B_filtered.csv", "sample_15a_filtered.csv"]
SEEDS = list(range(10))
DETECT_MIN_FRAC = 0.05


def structure(m):
    det = (m > 0).sum(0)
    tot = m.sum(0)
    srt = np.sort(tot)[::-1]
    return dict(cells=m.shape[0], genes=m.shape[1], median_umis=float(np.median(m.sum(1))),
                nonzero=float((m > 0).mean()),
                genes_in_le1_cell=int((det <= 1).sum()), genes_in_le3_cells=int((det <= 3).sum()),
                genes_in_ge5pct=int((det >= 0.05 * m.shape[0]).sum()),
                median_gene_detection_frac=float(np.median(det / m.shape[0])),
                top10_gene_umi_frac=float(srt[:10].sum() / srt.sum()),
                top100_gene_umi_frac=float(srt[:100].sum() / srt.sum()))


def run(m, label, **extra):
    g, _, _ = p20.gmp_cor(m)
    g.update(p20.mode_localisation(m, g["lambda_max_scr"]))
    g.pop("top6_cell_pr"); g.pop("top6_lambda")
    return dict(label=label, **extra, **structure(m), **g)


def petri_pool(pop):
    X, genes, bcs, _ = p24.load(pop)
    mrna = np.asarray(X.sum(1)).ravel()
    base = np.where((mrna > 9) & (mrna < 1000))[0]
    thr = p20.mrna_threshold(mrna[base], 1000)
    pool = base[mrna[base] >= thr]
    return X[pool].toarray().astype(float), genes


def fano_top(m, genes, n):
    amat = data_func.AnnMat(m.copy(), obj_names=np.arange(m.shape[0]).astype(str), var_names=genes)
    amat.filter_by_gene_dispersion(target_number=n, plot=False)
    return np.asarray(amat.filtered_var, dtype=bool)


def main():
    rows = []
    # A + B: manuscript matrices as published
    for f in MANUSCRIPT:
        amat = data_func.read_from_csv(os.path.join(REPO, "data_for_paper", f))
        m = amat.get_filtered_matrix().m.astype(float)
        rows.append(run(m, "manuscript:" + f))
        # same detection rule as PETRI-seq panel D (genes in >= 5% of cells; all of them, <2000)
        w = (m > 0).mean(0) >= DETECT_MIN_FRAC
        rows.append(run(m[:, w], "manuscript:%s:detected>=5%%" % f, panel_genes=int(w.sum())))
        for r in rows[-2:]:
            print({k: r.get(k) for k in ("label", "genes", "gmp_cor", "n_above", "top_mode_cell_pr",
                                         "max_cell_pr_above_thr", "genes_in_le3_cells")}, flush=True)
    adam_genes = set(g.lower() for g in data_func.read_from_csv(
        os.path.join(REPO, "data_for_paper", "adam_matrix_filtered2.csv")).var_names)

    for pop in p24.POPS:
        mpool, genes = petri_pool(pop)
        panels = {
            "fano2000 (as run)": fano_top(mpool, genes, 2000),
            "adam2 shared genes": np.array([g.lower() in adam_genes for g in genes]),
        }
        well = (mpool > 0).mean(0) >= DETECT_MIN_FRAC
        if well.sum() > 2000:
            sel = np.zeros(len(genes), bool)
            sel[np.where(well)[0][fano_top(mpool[:, well], genes[well], 2000)]] = True
        else:  # fewer than 2000 well-detected genes: take them all
            sel = well
        panels["detected>=5%% of cells (%d genes)" % sel.sum()] = sel
        for name, sel in panels.items():
            for seed in SEEDS:
                m, _ = p20.draw(mpool, sel, seed)
                rows.append(run(m, "petri:%s:%s" % (pop, name), seed=seed, panel_genes=int(sel.sum())))
            r = pd.DataFrame([x for x in rows if x["label"] == "petri:%s:%s" % (pop, name)])
            print(pop, name, "genes %d  GMP-Cor median %.2f (%.2f-%.2f)  topPR %.1f  maxPR_above %.0f  le3 %d"
                  % (sel.sum(), r.gmp_cor.median(), r.gmp_cor.min(), r.gmp_cor.max(),
                     r.top_mode_cell_pr.median(), r.max_cell_pr_above_thr.max(),
                     r.genes_in_le3_cells.median()), flush=True)

    d = pd.DataFrame(rows)
    num = [c for c in d.columns if c not in ("label",) and d[c].dtype != object]
    summ = d.groupby("label", sort=False)[num].median()
    rng = d.groupby("label", sort=False).gmp_cor.agg(["min", "max"]).add_prefix("gmp_cor_")
    summ = summ.join(rng)
    d.to_csv(os.path.join(OUT, "raw", TAG + "_rows.csv"), index=False)
    summ.to_csv(os.path.join(OUT, "raw", TAG + "_summary.csv"))
    with open(os.path.join(OUT, "logs", TAG + ".json"), "w") as fh:
        json.dump(dict(tag=TAG, manuscript=MANUSCRIPT, petri=list(p24.POPS), seeds=SEEDS,
                       detect_min_frac=DETECT_MIN_FRAC, params_2020=p20.PARAMS,
                       script=os.path.relpath(__file__, REPO)), fh, indent=1, default=str)
    pd.set_option("display.width", 250)
    print(summ[["gmp_cor", "gmp_cor_min", "gmp_cor_max", "n_above", "top_mode_cell_pr",
                "max_cell_pr_above_thr", "median_umis", "nonzero", "genes_in_le3_cells",
                "genes_in_ge5pct", "median_gene_detection_frac", "top10_gene_umi_frac",
                "top100_gene_umi_frac"]].round(3).to_string())


if __name__ == "__main__":
    main()
