"""GMP-Cor on PETRI-seq 2024 (Blattman et al., Nature 2024, GSE229435) - Reviewer #5, 2.4a.

Purpose: the same APPLICABILITY test as petri_seq_gmp_cor.py (PETRI-seq 2020, Exp. 2.01),
repeated on the rRNA-depleted 2024 protocol, which has larger per-population pools and a
technical replicate. Populations: wild-type MG1655 1 h after dilution from overnight
(early exponential) - WT_1hr_20220331 and its technical replicate WT_1hr_20220527.

Pipeline (identical to the 2020 runner; its functions are imported):
  1. Input: petri_seq_2024_export.R output (raw, non-downsampled genes x barcodes counts).
  2. Features: E. coli genes; the lumped 'rRNA' feature is dropped (16S analogue).
     Features are genes (5,395), not operons as in the 2020 GEO matrix.
  3. Cells: the authors' barcode filter (>9 and <1000 mRNA UMIs; Blattman 2024 Methods),
     then the highest integer mRNA-UMI threshold that leaves >= 1000 cells.
  4. Genes: top 2000 by Fano factor over that pool (AnnMat.filter_by_gene_dispersion).
  5-7. 10 random 1000-cell draws (seeds 0-9), get_eig_dist(norm='sum', 1), GMP-Cor with
     the mean-of-10-scrambles threshold. No permutation test. Depth not matched.

Outputs (timestamped): results/petri_seq/{figures,raw,logs}/
Run from scripts/:  python petri_seq_2024_gmp_cor.py
"""
import json
import os
import sys
import time
from datetime import datetime

import numpy as np
import pandas as pd
import scipy.io as sio
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, REPO)
sys.path.insert(0, HERE)
import src.data_functions as data_func  # noqa: E402
import petri_seq_gmp_cor as p20  # noqa: E402  (same gmp_cor / draw / plotting / localisation)

PROC = os.path.join(REPO, "data", "external", "PETRI_seq_GSE229435", "processed")
OUT = os.path.join(REPO, "results", "petri_seq")
STAMP = datetime.now().strftime("%Y%m%d_%H%M%S")
TAG = "petri_seq_2024_wt1hr_gmp_cor_" + STAMP
POPS = ("WT_1hr_20220331", "WT_1hr_20220527")
RESULT_2020 = "results/petri_seq/raw/petri_seq_2.01_gmp_cor_mrna1000_20261215_152349_draws.csv"

PARAMS = dict(
    dataset="GSE229435 (Blattman et al. 2024, rRNA-depleted PETRI-seq), E. coli MG1655 wild type, "
            "1 h after 1:100 dilution of an overnight culture into fresh medium",
    populations=list(POPS),
    source_rds="rnaseq_correlations/data/tavazoee_2024/GSE229435_seurat_full_with_CFT.rds",
    export_script="scripts/petri_seq_2024_export.R",
    features="genes (rRNA feature dropped)",
    mrna_umi_min_exclusive=9, mrna_umi_max_exclusive=1000,  # Blattman 2024 barcode filter
    mrna_threshold_target_cells=1000,
    **{k: p20.PARAMS[k] for k in ("n_cells", "n_genes", "draw_seeds", "norm_method", "norm_sum",
                                  "log", "scramble_reps_in_get_eig_dist")},
    gene_ranking="Fano factor (var/mean) over the population's thresholded pool",
    permutation_test=False,
    depth_matched=False,
)


def load(pop):
    X = sio.mmread(os.path.join(PROC, pop + "_counts.mtx")).tocsc().T.tocsr()  # barcodes x genes
    genes = pd.read_csv(os.path.join(PROC, pop + "_genes.csv")).gene.values
    bcs = pd.read_csv(os.path.join(PROC, pop + "_barcodes.csv")).barcode.values
    keep = genes != "rRNA"
    rrna = np.asarray(X[:, ~keep].sum(1)).ravel()
    X = X[:, keep]
    return X, genes[keep], bcs, rrna


def build(pop):
    X, genes, bcs, rrna = load(pop)
    mrna = np.asarray(X.sum(1)).ravel()
    base = np.where((mrna > PARAMS["mrna_umi_min_exclusive"])
                    & (mrna < PARAMS["mrna_umi_max_exclusive"]))[0]
    thr = p20.mrna_threshold(mrna[base], PARAMS["mrna_threshold_target_cells"])
    pool = base[mrna[base] >= thr]
    amat = data_func.AnnMat(X[pool].toarray().astype(float), obj_names=bcs[pool], var_names=genes)
    amat.filter_by_gene_dispersion(target_number=PARAMS["n_genes"], plot=False)
    sel = np.asarray(amat.filtered_var, dtype=bool)
    info = dict(barcodes=int(len(mrna)), cells_after_barcode_filter=int(len(base)),
                cells_ge_1000_mrna_excluded=int((mrna >= PARAMS["mrna_umi_max_exclusive"]).sum()),
                mrna_threshold=thr, pool_cells=int(len(pool)), genes_selected=int(sel.sum()),
                genes_detected_in_pool=int((amat.m.sum(0) > 0).sum()),
                pool_median_mrna_umis=float(np.median(mrna[pool])),
                pool_rrna_fraction=float(rrna[pool].sum() / (rrna[pool].sum() + mrna[pool].sum())))
    return amat.m, sel, genes, info


def main():
    for d in ("figures", "raw", "logs"):
        os.makedirs(os.path.join(OUT, d), exist_ok=True)
    t0 = time.time()
    rows_out, pool_info, spectra, gene_sets = [], {}, {}, {}
    for pop in POPS:
        mpool, sel, genes, info = build(pop)
        pool_info[pop] = info
        gene_sets[pop] = set(genes[sel])
        print(pop, info, flush=True)
        for seed in PARAMS["draw_seeds"]:
            m, _ = p20.draw(mpool, sel, seed)
            g, pcs, pcs1 = p20.gmp_cor(m)
            g.update(p20.mode_localisation(m, g["lambda_max_scr"]))
            pu = m.sum(1)
            rows_out.append(dict(population=pop, seed=seed, **g,
                                 gmp_cor_per_gene=g["gmp_cor"] / g["p_kept"],
                                 median_panel_umis=float(np.median(pu)),
                                 cells_zero_panel_umis=int((pu == 0).sum())))
            spectra[(pop, seed)] = (pcs, pcs1)
            r = rows_out[-1]
            print(pop, seed, "GMP-Cor %.2f  n_above %d  lmax %.2f  lscr %.2f  topPR %.1f  maxPR_above %.1f"
                  % (r["gmp_cor"], r["n_above"], r["lambda_max"], r["lambda_max_scr"],
                     r["top_mode_cell_pr"], r["max_cell_pr_above_thr"]), flush=True)
    d = pd.DataFrame(rows_out)
    summ = d.groupby("population").agg(
        gmp_cor_median=("gmp_cor", "median"), gmp_cor_min=("gmp_cor", "min"),
        gmp_cor_max=("gmp_cor", "max"),
        n_above_min=("n_above", "min"), n_above_max=("n_above", "max"),
        lambda_max_median=("lambda_max", "median"),
        lambda_max_scr_median=("lambda_max_scr", "median"),
        p_kept_min=("p_kept", "min"), p_kept_max=("p_kept", "max"),
        fraction_non_zero_median=("fraction_non_zero", "median"),
        median_panel_umis=("median_panel_umis", "median"),
        singleton_genes_min=("singleton_genes", "min"), singleton_genes_max=("singleton_genes", "max"),
        top_mode_cell_pr_min=("top_mode_cell_pr", "min"), top_mode_cell_pr_max=("top_mode_cell_pr", "max"),
        max_cell_pr_above_thr_max=("max_cell_pr_above_thr", "max"))
    for p in POPS:
        for k, v in pool_info[p].items():
            summ.loc[p, k] = v
    overlap = len(gene_sets[POPS[0]] & gene_sets[POPS[1]])

    # ---- figure: CCDF (seed 0) per population + GMP-Cor across draws, with the 2020 run for scale
    d20 = pd.read_csv(os.path.join(REPO, RESULT_2020))
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.6))
    for j, p in enumerate(POPS):
        r = d[(d.population == p) & (d.seed == 0)].iloc[0]
        p20.plot_ccdf(ax[j], *spectra[(p, 0)],
                      "PETRI-seq 2024, %s (draw seed 0)\nGMP-Cor = %.2f, %d modes above, nonzero = %.1f%%"
                      % (p, r.gmp_cor, r.n_above, 100 * r.fraction_non_zero))
    a = ax[2]
    groups = [(p.replace("_2022", "\n2022") + "\n(2024; median\n%.0f mRNA UMIs)" % pool_info[p]["pool_median_mrna_umis"],
               d[d.population == p].gmp_cor.values, "#3182bd") for p in POPS]
    groups.append(("2020 Exp. 2.01\nexponential", d20[d20.phase == "exponential"].gmp_cor.values, "gray"))
    for j, (lab, v, c) in enumerate(groups):
        a.scatter(np.full(len(v), j) + np.linspace(-0.12, 0.12, len(v)), v, color=c, s=18)
        a.hlines(np.median(v), j - 0.25, j + 0.25, color="k")
    a.set_xticks(range(len(groups)))
    a.set_xticklabels([g[0] for g in groups], fontsize=7)
    a.set_ylabel("GMP-Cor (1000 cells x 2000 features)", fontsize=9)
    a.set_title("10 random cell draws per population", fontsize=10)
    a.grid(True, axis="y", alpha=0.3)
    for a_ in ax:
        a_.tick_params(labelsize=8)
    fig.suptitle("Applicability of GMP-Cor to rRNA-depleted PETRI-seq (technical replicates); "
                 "no permutation test", fontsize=10)
    fig.tight_layout()
    for ext in ("svg", "png"):
        fig.savefig(os.path.join(OUT, "figures", TAG + "." + ext), dpi=200)

    with open(os.path.join(OUT, "raw", TAG + ".txt"), "w") as fh:
        fh.write("GMP-Cor applicability test on PETRI-seq 2024 (GSE229435), WT 1 h after dilution.\n")
        fh.write("Two technical replicates. No permutation test. Features are genes.\n\n")
        fh.write(summ.T.to_string() + "\n\nPer draw:\n" + d.to_string() + "\n\n")
        fh.write("Top-2000 gene overlap between replicates: %d\n" % overlap)
        fh.write("runtime %.0f s\n" % (time.time() - t0))
    d.to_csv(os.path.join(OUT, "raw", TAG + "_draws.csv"), index=False)
    summ.to_csv(os.path.join(OUT, "raw", TAG + "_summary.csv"))
    np.savez(os.path.join(OUT, "raw", TAG + "_spectra.npz"),
             **{"%s_seed%d" % k: np.vstack(v) for k, v in spectra.items()})
    with open(os.path.join(OUT, "logs", TAG + ".json"), "w") as fh:
        json.dump(dict(tag=TAG, params=PARAMS, pool=pool_info, draws=rows_out,
                       top2000_overlap_between_replicates=overlap,
                       script=os.path.relpath(__file__, REPO), inputs=sorted(os.listdir(PROC))),
                  fh, indent=1, default=float)
    print(summ.T.to_string())
    print("overlap", overlap, "runtime %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
