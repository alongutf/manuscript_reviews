"""Expira_biorep_t0A: does dropping laci and singleton-like genes BEFORE panel selection
rescue population-level correlation structure?

Context: in the published matrix (data_for_paper/Expira_biorep_t0A_filtered.csv,
GMP-Cor 32.7) the top modes are each carried by ~1 cell (genes detected in one cell
form a perfectly correlated z-scored block). Filtering those genes AFTER panel
selection left GMP-Cor ~1.4 on a shrunken 1211-gene panel. Here the filter is applied
before the top-2000 Fano selection, from the full source matrix.

Input (argv[1], default 'ampr'):
  'ampr'       data/filtered_by_ampr_EXPira_biorepIra_t0A.csv (15,385 barcodes) - the
               exact source of the published matrix (all 994 x 1997 entries identical).
  'unfiltered' ira_samples/EXP_biorep_t0A.csv (44,617 barcodes) - NOT the published
               source. Verified from the probe-level counts
               (Organize data for Alon/counts/ira, sample S9): it is exactly the
               max-probe aggregation (the standard get_annotated_data default).
               The ampr file matches neither max nor sum of that probe file (~40%
               of entries dropped at all UMI levels, plus genes absent from the
               probe annotation), so it likely comes from a different mapping run.

Cells: the 994 published barcodes in every variant, so only the gene panel changes.

Variants
  A  published gene panel (1997 genes, laci kept)                 ~ published pipeline
  B  published panel, laci dropped
  C  published panel, laci dropped, then genes in <= 3 cells dropped   (post-hoc filter)
  D  all genes, laci + 'Unnamed: 1' dropped, genes in <= 3 cells dropped,
     THEN top 2000 by Fano factor on the 994 cells                 (filter first)
  E  as D but without the singleton filter (top 2000 Fano, laci dropped) - isolates
     the effect of the filter from the effect of re-selecting the panel
  F  laci + 'Unnamed: 1' dropped, top 2000 by MEAN expression on the 994 cells
  G  as F, top 1000 by mean (only the well-sampled genes; p differs, compare per gene)

GMP-Cor: af.get_eig_dist(norm=True, norm_method='sum', norm_sum=1), 5 scramble seeds.
Mode localisation: participation ratio of cell scores / gene loadings, top 8 modes.

Run from scripts/:  python expira_gene_filter.py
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
import src.analysis_functions as af  # noqa: E402
from eigenvalue_permutation_test import prep  # noqa: E402

SOURCES = {
    # exact source of the published matrix (published = this file, 994 cells x 1997 genes)
    "ampr": r"C:\Users\owner\Documents\Projects\rnaseq_correlations\data\filtered_by_ampr_EXPira_biorepIra_t0A.csv",
    # unfiltered matrix = exact max-probe aggregation of the probe counts (not the published source)
    "unfiltered": r"C:\Users\owner\Documents\Projects\rnaseq_correlations\data\ira_samples\EXP_biorep_t0A.csv",
}
SOURCE = sys.argv[1] if len(sys.argv) > 1 else "ampr"
RAW = SOURCES[SOURCE]
PUB = os.path.join(REPO, "data_for_paper", "Expira_biorep_t0A_filtered.csv")
OUT = os.path.join(REPO, "results", "expira_gene_filter")
STAMP = datetime.now().strftime("%Y%m%d_%H%M%S")
TAG = "expira_gene_filter_%s_" % SOURCE + STAMP
PARAMS = dict(min_cells=4, n_genes=2000, seeds=list(range(5)), drop=["laci", "unnamed: 1"],  # matched case-insensitively
              norm_method="sum", norm_sum=1, log=False, top_modes=8)


def gmp(m):
    out = []
    for s in PARAMS["seeds"]:
        np.random.seed(s)
        pcs, pcs1, _ = af.get_eig_dist(m, norm=True, log=False,
                                       norm_method=PARAMS["norm_method"], norm_sum=PARAMS["norm_sum"])
        t = pcs1.max()
        out.append(dict(gmp_cor=float(np.sum(pcs[pcs > t] - t)), n_above=int((pcs > t).sum()),
                        lambda_max=float(pcs.max()), lambda_max_scr=float(t), p_kept=int(pcs.size)))
    return pd.DataFrame(out)


def modes(m, thr):
    mm = m[:, (m > 0).sum(0) > 0]
    M = prep(mm.astype(float))
    u, s, vt = np.linalg.svd(M, full_matrices=False)
    lam = s ** 2 / M.shape[0]
    k = PARAMS["top_modes"]
    cpr = np.array([(u[:, i] ** 2).sum() ** 2 / (u[:, i] ** 4).sum() for i in range(len(lam))])
    gpr = np.array([1 / (vt[i] ** 4).sum() for i in range(k)])
    above = lam > thr
    exc = lam[above] - thr
    return dict(top_lambda=lam[:k].round(2).tolist(), top_cell_pr=cpr[:k].round(1).tolist(),
                top_gene_pr=gpr.round(0).tolist(),
                excess_from_modes_le5_cells=float(exc[cpr[above] <= 5].sum()),
                excess_total=float(exc.sum()))


def describe(m):
    det = (m > 0).sum(0)
    mu = m.mean(0)
    F = np.where(mu > 0, m.var(0) / np.where(mu > 0, mu, 1), np.nan)
    return dict(genes=int(m.shape[1]), median_umis=float(np.median(m.sum(1))),
                frac_nonzero=float((m > 0).mean()),
                genes_in_1_2_3_cells=[int((det == k).sum()) for k in (1, 2, 3)],
                median_fano=float(np.nanmedian(F)))


def main():
    for d in ("raw", "logs"):
        os.makedirs(os.path.join(OUT, d), exist_ok=True)
    raw = pd.read_csv(RAW, index_col=0).fillna(0)   # ampr file stores zeros as blanks
    genes = raw.columns.astype(str)
    pub = pd.read_csv(PUB, index_col=0)
    tot = raw.values.sum(1)
    X = raw.loc[pub.index].values.astype(float)          # 994 published cells

    stats = dict(
        barcodes=int(raw.shape[0]), features=int(raw.shape[1]), total_umis=int(tot.sum()),
        barcodes_ge154=int((tot >= 154).sum()),
        published_cells_total_umis=dict(min=float(X.sum(1).min()), median=float(np.median(X.sum(1))),
                                        max=float(X.sum(1).max())),
        top_features_share=(raw.sum(0).sort_values(ascending=False).head(15) / tot.sum()).round(4).to_dict(),
        features_detected_in_994_cells=int(((X > 0).sum(0) > 0).sum()),
    )

    low = pd.Index([g.lower() for g in genes])
    pub_idx = low.get_indexer([c for c in pub.columns])
    pub_idx = pub_idx[pub_idx >= 0]
    laci = int(np.where(low == "laci")[0][0])
    drop = np.isin(low, PARAMS["drop"])

    det = (X > 0).sum(0)
    mu = X.mean(0)
    fano = np.where(mu > 0, X.var(0) / np.where(mu > 0, mu, 1), 0)

    def top_fano(mask):
        idx = np.where(mask)[0]
        return idx[np.argsort(-fano[idx])[:PARAMS["n_genes"]]]

    def top_mean(mask, n):
        idx = np.where(mask)[0]
        return idx[np.argsort(-mu[idx])[:n]]

    variants = {
        "A_published_panel": pub_idx,
        "B_published_minus_laci": pub_idx[pub_idx != laci],
        "C_published_minus_laci_posthoc_filter": pub_idx[(pub_idx != laci) & (det[pub_idx] >= PARAMS["min_cells"])],
        "D_filter_first_top2000_fano": top_fano(~drop & (det >= PARAMS["min_cells"])),
        "E_no_filter_top2000_fano": top_fano(~drop & (det > 0)),
        "F_top2000_mean": top_mean(~drop & (det > 0), 2000),
        "G_top1000_mean": top_mean(~drop & (det > 0), 1000),
    }
    res = {}
    for name, gi in variants.items():
        m = X[:, gi]
        g = gmp(m)
        res[name] = dict(**describe(m), gmp_cor_seeds=g.gmp_cor.round(3).tolist(),
                         gmp_cor_median=float(g.gmp_cor.median()),
                         gmp_cor_per_gene=float(g.gmp_cor.median() / g.p_kept.iloc[0]),
                         n_above=g.n_above.tolist(), lambda_max=float(g.lambda_max.iloc[0]),
                         lambda_max_scr_median=float(g.lambda_max_scr.median()),
                         p_kept=int(g.p_kept.iloc[0]),
                         **modes(m, float(g.lambda_max_scr.median())),
                         min_cells_detected=int(det[gi].min()),
                         min_mean=float(mu[gi].min()),
                         genes_list=genes[gi].tolist())
        print(name, {k: v for k, v in res[name].items() if k != "genes_list"}, flush=True)

    ov = len(set(res["D_filter_first_top2000_fano"]["genes_list"]) & set(genes[pub_idx]))
    keys = ["genes", "p_kept", "min_cells_detected", "min_mean", "median_umis", "frac_nonzero", "genes_in_1_2_3_cells", "median_fano",
            "lambda_max", "lambda_max_scr_median", "n_above", "gmp_cor_median", "gmp_cor_seeds",
            "gmp_cor_per_gene", "top_lambda", "top_cell_pr", "top_gene_pr",
            "excess_from_modes_le5_cells", "excess_total"]
    tab = pd.DataFrame({k: [res[v][k] for v in res] for k in keys}, index=list(res)).T
    with open(os.path.join(OUT, "raw", TAG + ".txt"), "w") as fh:
        fh.write("Expira_biorep_t0A - gene filtering before vs after panel selection\n\n")
        fh.write(json.dumps(stats, indent=1) + "\n\n")
        fh.write(tab.to_string() + "\n\n")
        fh.write("D panel overlap with published panel: %d genes\n" % ov)
    with open(os.path.join(OUT, "logs", TAG + ".json"), "w") as fh:
        json.dump(dict(tag=TAG, params=PARAMS, raw=RAW, published=PUB, stats=stats,
                       results=res, d_overlap_with_published=ov,
                       script=os.path.relpath(__file__, REPO)), fh, indent=1)
    print(json.dumps(stats, indent=1))
    print(tab.to_string())
    print("D overlap with published panel:", ov)


if __name__ == "__main__":
    main()
