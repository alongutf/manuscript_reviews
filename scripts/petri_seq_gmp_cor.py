"""GMP-Cor on PETRI-seq Experiment 2.01 (Blattman et al. 2020, GSE141018) - Reviewer #5, 2.4a.

Purpose: test whether the GMP-Cor pipeline is APPLICABLE to split-pool (non-droplet)
PETRI-seq data. It is NOT meant to compare correlation strength between exponential
and stationary phase: depth is deliberately NOT matched (stationary cells carry ~8x
fewer mRNA UMIs), so any exponential/stationary difference is confounded with depth.

Pipeline (mirrors the manuscript Methods, applied per growth phase):
  1. Input: scripts/petri_seq_import.py output (sparse barcode x operon matrix).
  2. Features: E. coli sense operons only. Dropped: the lumped rRNA feature
     (analogue of the 16S probe the manuscript omits), all anti-sense features,
     all S. aureus features. 2.01 cells are wild type, so there are no plasmid genes.
  3. Cells: species purity + PETRI-seq's own cell call for 2.01 (>=90% of UMIs E. coli and >128 total
     E. coli UMIs, Blattman et al. Extended Data Fig. 6h) plus >=15 mRNA UMIs (their
     PCA filter). Phase from the RT (round-1) barcode: columns 1-6 exponential, 7-12
     stationary. Then, as in the manuscript, a lower mRNA-UMI threshold chosen so
     that ~1000 cells pass (set separately per phase: each phase is its own
     condition with a single dataset).
  4. Genes: top 2000 operons by Fano factor (var/mean) over the called-cell pool of
     that phase (AnnMat.filter_by_gene_dispersion(target_number=2000)).
  5. Cells: random draw of 1000 from the pool -> 1000 x 2000 matrix.
  6. GMP-Cor: af.get_eig_dist(norm=True, norm_method='sum', norm_sum=1) exactly as
     for data_for_paper; GMP-Cor = sum(lambda_i - lambda_max^scr) over lambda_i >
     lambda_max^scr (mean of 10 scrambles).
  7. Repeated over 10 independent random 1000-cell draws (seeds 0-9, same genes);
     reported as median and range. No B=2000 permutation test (runtime).

Outputs (timestamped): results/petri_seq/{figures,raw,logs}/

Run from scripts/:  python petri_seq_gmp_cor.py
"""
import json
import os
import sys
import time
from datetime import datetime

import numpy as np
import pandas as pd
import scipy.sparse as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, REPO)
sys.path.insert(0, HERE)
import src.analysis_functions as af  # noqa: E402
import src.data_functions as data_func  # noqa: E402

# ---------------------------------------------------------------- parameters
PROC = os.path.join(REPO, "data", "external", "PETRI_seq_GSE141018", "processed")
OUT = os.path.join(REPO, "results", "petri_seq")
METRICS = os.path.join(REPO, "results", "data_metrics", "data_metrics.csv")
STAMP = datetime.now().strftime("%Y%m%d_%H%M%S")
TAG = "petri_seq_2.01_gmp_cor_mrna1000_" + STAMP

PARAMS = dict(
    dataset="GSE141018 / GSM4489500 (PETRI-seq Experiment 2.01, E. coli MG1655 wild type)",
    species_purity_min=0.9,          # fraction of barcode UMIs that are E. coli
    ecoli_total_umi_min=128,         # strict '>' ; Blattman et al. ED Fig. 6h
    mrna_umi_min=15,                 # '>=' ; Blattman et al. PCA filter (floor)
    mrna_threshold_target_cells=1000,  # per phase: highest integer mRNA threshold
                                       # leaving >= this many cells (manuscript-style)
    n_cells=1000,
    n_genes=2000,
    gene_ranking="Fano factor (var/mean) over the phase's called-cell pool",
    draw_seeds=list(range(10)),      # 10 independent 1000-cell draws, same genes
    norm_method="sum", norm_sum=1, log=False, scramble_reps_in_get_eig_dist=10,
    permutation_test=False,          # dropped for runtime (user decision 2026-12-15)
    depth_matched=False,
)


# ---------------------------------------------------------------- data
def load():
    X = sp.load_npz(os.path.join(PROC, "petri_2.01_counts.npz")).tocsr()
    f = pd.read_csv(os.path.join(PROC, "petri_2.01_features.csv"))
    b = pd.read_csv(os.path.join(PROC, "petri_2.01_barcodes.csv"))
    keep = (f.species.eq("E. coli") & ~f.antisense & ~f.name.eq("rRNA")).values
    Xm = X[:, keep]
    feats = f.loc[keep, "feature"].str.replace("U00096:", "", regex=False).values
    b["ecoli_mrna"] = np.asarray(Xm.sum(1)).ravel()
    called = ((b.ecoli_frac >= PARAMS["species_purity_min"])
              & (b.ecoli_total > PARAMS["ecoli_total_umi_min"])
              & (b.ecoli_mrna >= PARAMS["mrna_umi_min"]))
    return Xm, feats, b, called.values


def mrna_threshold(mrna, target):
    """Highest integer t with #{mrna >= t} >= target (manuscript: ~1000 cells pass)."""
    srt = np.sort(mrna)[::-1]
    return int(srt[min(target, len(srt)) - 1])


def build_matrix(Xm, feats, b, called, phase):
    base = np.where(called & (b.phase == phase).values)[0]
    thr = mrna_threshold(b.ecoli_mrna.values[base], PARAMS["mrna_threshold_target_cells"])
    pool = base[b.ecoli_mrna.values[base] >= thr]
    amat = data_func.AnnMat(Xm[pool].toarray().astype(float),
                            obj_names=b.barcode.values[pool], var_names=feats)
    amat.filter_by_gene_dispersion(target_number=PARAMS["n_genes"], plot=False)
    genes = np.asarray(amat.filtered_var, dtype=bool)
    return amat.m, genes, pool, thr


def draw(mpool, genes, seed):
    rng = np.random.default_rng(seed)
    rows = rng.choice(mpool.shape[0], PARAMS["n_cells"], replace=False)
    return mpool[np.ix_(rows, np.where(genes)[0])], rows


def gmp_cor(m):
    pcs, pcs1, fnz = af.get_eig_dist(m, norm=True, log=False,
                                     norm_method=PARAMS["norm_method"],
                                     norm_sum=PARAMS["norm_sum"])
    thr = pcs1.max()
    return dict(gmp_cor=float(np.sum(pcs[pcs > thr] - thr)), lambda_max=float(pcs.max()),
                lambda_max_scr=float(thr), n_above=int((pcs > thr).sum()),
                p_kept=int(pcs.size), fraction_non_zero=float(fnz)), pcs, pcs1


# ---------------------------------------------------------------- plotting
def plot_ccdf(ax, pcs, pcs1, title):
    """Same CCDF layout as scripts/cancer_pc9_correlation_analysis.py."""
    pcs = np.sort(pcs[pcs > 0])
    pcs1 = np.sort(pcs1[pcs1 > 0])
    ccdf = lambda n: 1 - np.arange(1, n + 1) / n + 1 / n
    thr = pcs1.max()
    sig = pcs > thr
    ax.loglog(pcs[~sig], ccdf(len(pcs))[~sig], ".", ls="-", color="darkgray", ms=3,
              alpha=0.7, label="original (below threshold)")
    ax.loglog(pcs[sig], ccdf(len(pcs))[sig], ".", ls="-", color="#3182bd", ms=3,
              label="original (signal)")
    ax.loglog(pcs1, ccdf(len(pcs1)), ".", ls="-", color="#de2d26", ms=3, alpha=0.7,
              label="scrambled")
    ax.axvline(thr, color="k", ls="--", alpha=0.6)
    a = PARAMS["n_genes"] / PARAMS["n_cells"]
    ax.axvline((1 + np.sqrt(a)) ** 2, color="k", ls=":", alpha=0.5)
    ax.text(thr * 1.1, 0.8, r"$\lambda_\mathrm{max}^\mathrm{scr}$",
            transform=ax.get_xaxis_transform(), fontsize=8, alpha=0.7)
    ax.set_xlim(1e-1, pcs.max() * 1.5)
    ax.grid(True, which="both", alpha=0.3)
    ax.set_xlabel(r"$\lambda$")
    ax.set_ylabel(r"$P(X>\lambda)$")
    ax.set_title(title, fontsize=10)
    ax.legend(fontsize=7, loc="lower left")


def mode_localisation(m, thr, k=6):
    """How many cells/genes carry the leading modes (same preprocessing as get_eig_dist).

    Participation ratio PR = (sum x^2)^2 / sum x^4 of a mode's cell scores (u*s) or
    gene loadings (v): ~1 means the mode is one cell; ~N means spread over N.
    Also counts genes detected in exactly one cell of the draw: after z-scoring, a
    set of such genes that co-occur in one cell forms an eigenvalue ~ their number.
    """
    mm = m[:, (m > 0).sum(0) >= 1]
    z = af.z_transform(af.normalize(mm.copy(), method="sum", target_sum=1))
    u, s, vt = np.linalg.svd(z, full_matrices=False)
    lam = s ** 2 / z.shape[0]
    cpr = [float((u[:, i] ** 2).sum() ** 2 / (u[:, i] ** 4).sum()) for i in range(k)]
    gpr = [float(1 / (vt[i] ** 4).sum()) for i in range(k)]
    above = [i for i in range(k) if lam[i] > thr]
    return dict(singleton_genes=int(((mm > 0).sum(0) == 1).sum()),
                top_mode_cell_pr=cpr[0], top_mode_gene_pr=gpr[0],
                max_cell_pr_above_thr=max([cpr[i] for i in above], default=np.nan),
                top6_cell_pr=cpr, top6_lambda=lam[:k].tolist())


# ---------------------------------------------------------------- main
PHASES = ("exponential", "stationary")


def main():
    for d in ("figures", "raw", "logs"):
        os.makedirs(os.path.join(OUT, d), exist_ok=True)
    t0 = time.time()
    Xm, feats, b, called = load()
    rows_out, pool_info, spectra, gene_sets = [], {}, {}, {}
    for phase in PHASES:
        mpool, genes, pool, thr = build_matrix(Xm, feats, b, called, phase)
        gene_sets[phase] = set(feats[genes])
        pool_info[phase] = dict(
            mrna_threshold=thr,
            cells_before_mrna_threshold=int((called & (b.phase == phase).values).sum()),
            called_cells=int(len(pool)), genes_selected=int(genes.sum()),
            genes_detected_in_pool=int((mpool.sum(0) > 0).sum()),
            pool_median_mrna_umis=float(np.median(mpool.sum(1))))
        for seed in PARAMS["draw_seeds"]:
            m, rows = draw(mpool, genes, seed)
            g, pcs, pcs1 = gmp_cor(m)
            g.update(mode_localisation(m, g["lambda_max_scr"]))
            pu = m.sum(1)
            rows_out.append(dict(phase=phase, seed=seed, **g,
                                 gmp_cor_per_gene=g["gmp_cor"] / g["p_kept"],
                                 median_panel_umis=float(np.median(pu)),
                                 mean_panel_umis=float(pu.mean()),
                                 cells_zero_panel_umis=int((pu == 0).sum())))
            spectra[(phase, seed)] = (pcs, pcs1)
            print(rows_out[-1], flush=True)
    d = pd.DataFrame(rows_out)
    summ = d.groupby("phase").agg(
        gmp_cor_median=("gmp_cor", "median"), gmp_cor_min=("gmp_cor", "min"),
        gmp_cor_max=("gmp_cor", "max"), gmp_cor_mean=("gmp_cor", "mean"),
        gmp_cor_sd=("gmp_cor", "std"),
        n_above_median=("n_above", "median"), n_above_min=("n_above", "min"),
        n_above_max=("n_above", "max"),
        lambda_max_median=("lambda_max", "median"),
        lambda_max_scr_median=("lambda_max_scr", "median"),
        p_kept_min=("p_kept", "min"),
        fraction_non_zero_median=("fraction_non_zero", "median"),
        median_panel_umis=("median_panel_umis", "median"))
    for ph in PHASES:
        for k, v in pool_info[ph].items():
            summ.loc[ph, k] = v
    overlap = len(gene_sets["exponential"] & gene_sets["stationary"])

    dm = pd.read_csv(METRICS, index_col=0)
    ctx = dm[["file_name", "category", "sum_denoised_ev", "max_ev", "max_ev_scrambled",
              "fraction_non-zero", "n_above_threshold"]]

    # ---- figure: CCDF of seed-0 draw per phase + GMP-Cor across draws
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.6))
    for j, ph in enumerate(PHASES):
        r = d[(d.phase == ph) & (d.seed == 0)].iloc[0]
        plot_ccdf(ax[j], *spectra[(ph, 0)],
                  "PETRI-seq 2.01, %s (draw seed 0)\nGMP-Cor = %.2f, %d modes above, "
                  "nonzero = %.1f%%" % (ph, r.gmp_cor, r.n_above, 100 * r.fraction_non_zero))
    a = ax[2]
    for j, ph in enumerate(PHASES):
        v = d[d.phase == ph].gmp_cor.values
        a.scatter(np.full(len(v), j) + np.linspace(-0.12, 0.12, len(v)), v,
                  color=("#3182bd", "#de2d26")[j], s=18)
        a.hlines(np.median(v), j - 0.25, j + 0.25, color="k")
    a.set_xticks([0, 1])
    a.set_xticklabels(["exponential\nmedian %.0f mRNA UMIs" % pool_info["exponential"]["pool_median_mrna_umis"],
                       "stationary\nmedian %.0f mRNA UMIs" % pool_info["stationary"]["pool_median_mrna_umis"]])
    a.set_ylabel("GMP-Cor (1000 cells x 2000 operons)", fontsize=9)
    a.set_title("10 random cell draws per phase", fontsize=10)
    a.set_xlim(-0.6, 1.6)
    a.grid(True, axis="y", alpha=0.3)
    for a_ in ax:
        a_.tick_params(labelsize=8)
        a_.xaxis.label.set_size(9)
        a_.yaxis.label.set_size(9)
    fig.suptitle("Depth NOT matched between phases: this tests applicability, "
                 "not exponential vs stationary biology", fontsize=10)
    fig.tight_layout()
    for ext in ("svg", "png"):
        fig.savefig(os.path.join(OUT, "figures", TAG + "." + ext), dpi=200)

    with open(os.path.join(OUT, "raw", TAG + ".txt"), "w") as fh:
        fh.write("GMP-Cor applicability test on PETRI-seq 2.01 (split-pool, non-droplet).\n")
        fh.write("Depth is NOT matched between phases; do not read exp vs stat as biology.\n")
        fh.write("No permutation test was run.\n\n")
        fh.write(summ.T.to_string() + "\n\nPer draw:\n" + d.to_string() + "\n\n")
        fh.write("Top-2000 operon overlap between phases: %d\n" % overlap)
        fh.write("MP edge (1+sqrt(alpha))^2, alpha=2: %.3f\n\n" % ((1 + np.sqrt(2)) ** 2))
        fh.write("Manuscript datasets (results/data_metrics/data_metrics.csv), for scale:\n")
        fh.write(ctx.to_string() + "\n\nruntime %.0f s\n" % (time.time() - t0))
    d.to_csv(os.path.join(OUT, "raw", TAG + "_draws.csv"), index=False)
    summ.to_csv(os.path.join(OUT, "raw", TAG + "_summary.csv"))
    np.savez(os.path.join(OUT, "raw", TAG + "_spectra.npz"),
             **{"%s_seed%d" % k: np.vstack(v) for k, v in spectra.items()})
    with open(os.path.join(OUT, "logs", TAG + ".json"), "w") as fh:
        json.dump(dict(tag=TAG, params=PARAMS, pool=pool_info, draws=rows_out,
                       top2000_overlap=overlap, script=os.path.relpath(__file__, REPO),
                       inputs=sorted(os.listdir(PROC))), fh, indent=1)
    print(summ.T.to_string())
    print("overlap", overlap, "runtime %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
