"""Summary figure of the latest PETRI-seq GMP-Cor variant (Reviewer #5, comment 2.4a).

Variant A2 of petri_seq_notebook_reproduction.py (manuscript-consistent cell selection):
  1. cells ranked by TOTAL UMIs with rRNA included: old AnnMat.filter_by_umi_count(0, 10000, target_cells=800);
  2. then old remove_non_protein_coding_genes (drops rRNA and non-coding features);
  3. then genes by mean: filter_by_mean_expression(target_number=1600);
  4. old af.get_eig_dist(norm=True, norm_method='sum', norm_sum=1): one scramble per call;
  5. GMP-Cor = sum(lambda - max scrambled lambda) over lambda > max scrambled lambda.
The spectrum and the headline value use scramble seed 0, as in the reproduction run; the GMP-Cor panel
also shows 10 scramble seeds (cells and genes are deterministic, so only the null varies).

Populations: Blattman et al., Nature 2024 (GSE229435), growing cultures.
  WT_1hr_20220331 and its technical replicate WT_1hr_20220527 (the latter has no CSV in
  rnaseq_correlations/data/tavazoee_2024, so it is read from the mtx export of
  petri_seq_2024_export.R; WT_1hr_20220331 is also run from the mtx as a loader cross-check).
  Other populations can be passed on the command line (see Run below); the priority-1 run added
  t1_undil_WT_20210722 (steady exponential, bioreactor), wt_1hr_20231016 and CFT073_1hr_20231016.

Figure (manuscript format of figure2.py panels E-G): loglog CCDF of empirical eigenvalues
(grey below / blue above the scrambled maximum) vs scrambled (black), dashed line at the threshold;
a GMP-Cor panel; and a table of cell and gene statistics.

Outputs: results/petri_seq/{figures,raw,logs}/petri_seq_summary_figure_<stamp>.*
Run from scripts/:  python petri_seq_summary_figure.py [POP1,POP2,... [label]]
Populations without a CSV are read from the mtx export (petri_seq_2024_export.R POP ...).
"""
import importlib.util
import json
import os
import sys
from datetime import datetime

import numpy as np
import pandas as pd
import scipy.io
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
OLD = r"C:\Users\owner\Documents\Projects\rnaseq_correlations"
CSV_DIR = os.path.join(OLD, "data", "tavazoee_2024")
MTX_DIR = os.path.join(REPO, "data", "external", "PETRI_seq_GSE229435", "processed")
OUT = os.path.join(REPO, "results", "petri_seq")
STAMP = datetime.now().strftime("%Y%m%d_%H%M%S")
TAG = "petri_seq_summary_figure_" + STAMP

# populations in plotting order; source is the CSV in CSV_DIR when present, else the mtx export
POPS = ["WT_1hr_20220331", "WT_1hr_20220527", "d1_1hr_1_20220807", "t1_20min_WT_20210722",
        "tet1hr_20230919", "metG_pre_20231016"]
if len(sys.argv) > 1:  # optional: comma-separated population list, then a label for the output tag
    POPS = sys.argv[1].split(",")
    if len(sys.argv) > 2:
        TAG = TAG.replace("_figure_", "_figure_" + sys.argv[2] + "_")
POPS = [(p, "csv" if os.path.exists(os.path.join(CSV_DIR, p + ".csv")) else "mtx") for p in POPS]
CROSS_CHECK = ("WT_1hr_20220331", "mtx")
TARGET_CELLS, UMI_MAX, TARGET_GENES = 800, 10000, 1600
SEED, N_SEEDS = 0, 10
FEW_CELL_PR = 20  # top mode carried by fewer cells than this -> flagged as a few-cell mode
fsize = 10


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


sys.path.insert(0, OLD)
old_af = load_module("old_af", os.path.join(OLD, "src", "analysis_functions.py"))
old_df = load_module("old_df", os.path.join(OLD, "src", "data_functions.py"))


def read_pop(pop, source):
    if source == "csv":
        return old_df.read_from_csv(os.path.join(CSV_DIR, pop + ".csv"))
    m = scipy.io.mmread(os.path.join(MTX_DIR, pop + "_counts.mtx")).T.toarray().astype(float)
    genes = pd.read_csv(os.path.join(MTX_DIR, pop + "_genes.csv"))["gene"].to_numpy()
    bcs = pd.read_csv(os.path.join(MTX_DIR, pop + "_barcodes.csv"))["barcode"].to_numpy()
    return old_df.AnnMat(m, bcs, genes)


def a2_matrix(amat, names_out=None):
    """Variant A2. Returns the cell x gene matrix and selection statistics. Needs cwd = OLD/scripts.
    If names_out (a dict) is given, the selected cell barcodes and gene names are stored in it."""
    m0 = amat.m
    ir = np.where(amat.var_names == "rRNA")[0]
    tot0 = m0.sum(1)
    st = dict(barcodes=int(m0.shape[0]), features=int(m0.shape[1]))
    amat.filter_by_umi_count(0, UMI_MAX, target_cells=TARGET_CELLS, plot=False)
    sel = amat.filtered_obj.copy()
    msel = m0[sel]
    tot = msel.sum(1)
    rrna = msel[:, ir].sum(1) if len(ir) else np.zeros(len(tot))
    st.update(cells=int(sel.sum()), min_total_umi=float(tot.min()), median_total_umi=float(np.median(tot)),
              median_rrna_frac=float(np.median(rrna / tot)), median_total_umi_all=float(np.median(tot0)))
    amat = amat.get_filtered_matrix()
    amat = old_df.remove_non_protein_coding_genes(amat)
    st["coding_features"] = int(amat.m.shape[1])
    st["coding_detected"] = int((amat.m.sum(0) > 0).sum())
    amat.reset_filters()
    amat.filter_by_mean_expression(target_number=TARGET_GENES, plot=False)
    fm = amat.get_filtered_matrix()
    m = fm.m.astype(float)
    if names_out is not None:
        names_out.update(cells=np.asarray(fm.obj_names), genes=np.asarray(fm.var_names))
    mrna_all = amat.m.sum(1)  # coding-gene UMIs per selected cell, before gene selection
    st.update(genes=int(m.shape[1]), median_mrna_umi=float(np.median(mrna_all)),
              median_panel_umi=float(np.median(m.sum(1))), nonzero=float((m > 0).mean()),
              median_cells_per_gene=float(np.median((m > 0).sum(0))),
              genes_le3_cells=int(((m > 0).sum(0) <= 3).sum()))
    return m, st


def gmp(pcs, pcs1):
    thr = pcs1.max()
    return float(np.sum(pcs[pcs > thr] - thr)), float(pcs.max()), float(thr), int((pcs > thr).sum())


def mode_prs(m, k):
    z = old_af.z_transform(old_af.normalize(m.copy(), method="sum", target_sum=1))
    u, _, _ = np.linalg.svd(z, full_matrices=False)
    return [float((u[:, i] ** 2).sum() ** 2 / (u[:, i] ** 4).sum()) for i in range(k)]


def run(pop, source):
    m, st = a2_matrix(read_pop(pop, source))
    runs = []
    for s in range(N_SEEDS):
        np.random.seed(s)
        pcs, pcs1 = old_af.get_eig_dist(m, norm=True, log=False, norm_method="sum", norm_sum=1)
        runs.append((np.asarray(pcs, float), np.asarray(pcs1, float)))
    pcs, pcs1 = runs[SEED]
    g, lmax, thr, nab = gmp(pcs, pcs1)
    seeds = [gmp(a, b)[0] for a, b in runs]
    prs = mode_prs(m[m.sum(1) > 0], max(nab, 1))
    st.update(population=pop, source=source, gmp_cor=g, lambda_max=lmax, lambda_max_scr=thr, n_above=nab,
              gmp_cor_per_gene=g / m.shape[1], gmp_cor_seeds=seeds, gmp_cor_seed_median=float(np.median(seeds)),
              gmp_cor_seed_min=float(min(seeds)), gmp_cor_seed_max=float(max(seeds)),
              top_mode_cell_pr=prs[0], mode_cell_prs=prs[:nab],
              n_modes_few_cell=int(sum(p < FEW_CELL_PR for p in prs[:nab])))
    print({k: v for k, v in st.items() if k not in ("gmp_cor_seeds", "mode_cell_prs")}, flush=True)
    return st, pcs, pcs1


def draw_ccdf(ax, data1, data2, markersize=2.5):
    """Same encoding as figure2.py _draw_ccdf: grey spurious, blue signal, black scrambled."""
    x2 = float(np.max(data2))
    d1s, d2s = np.sort(data1), np.sort(data2)
    ccdf1 = 1 - np.arange(1, len(d1s) + 1) / len(d1s) + 1 / len(d1s)
    ccdf2 = 1 - np.arange(1, len(d2s) + 1) / len(d2s) + 1 / len(d2s)
    spurious = d1s < x2
    ax.loglog(d1s[spurious], ccdf1[spurious], '.', linestyle='-', color='darkgray', alpha=0.7,
              label='spurious', markersize=markersize)
    ax.loglog(d1s[~spurious], ccdf1[~spurious], '.', linestyle='-', color='skyblue', label='signal',
              markersize=markersize)
    ax.loglog(d2s, ccdf2, '.', linestyle='-', color='black', alpha=0.5, label='scrambled',
              markersize=markersize)
    ax.set_xlim([0.1, np.max(d1s) * 1.5])
    ax.axvline(x2, color='k', linestyle='--', alpha=0.6)


def short(pop):
    for y in ("_2020", "_2021", "_2022", "_2023"):
        pop = pop.replace(y, "\n" + y[1:])
    return pop


def make_figure(rows, spectra, path_base):
    """Layout in inches so any number of populations fits: CCDF grid (3 per row), GMP-Cor bars, table."""
    plt.close("all")
    n = len(rows)
    ncol, nrow = 3, int(np.ceil(n / 3))
    W = 7.5
    top, ccdf_h, ccdf_gap, bar_h, bar_gap, row_h, head_h, foot_h = 0.45, 1.75, 0.62, 1.35, 0.85, 0.2, 0.45, 0.45
    tab_h = head_h + n * row_h
    H = top + nrow * (ccdf_h + ccdf_gap) + bar_h + bar_gap + 0.35 + tab_h + foot_h
    fig = plt.figure(figsize=(W, H))

    def rect(x_in, y_top_in, w_in, h_in):  # inches from the top-left -> figure fraction
        return [x_in / W, 1 - (y_top_in + h_in) / H, w_in / W, h_in / H]

    w, dx, x0 = 1.9, 2.37, 0.62
    for i, st in enumerate(rows):
        r, c = divmod(i, ncol)
        ax = fig.add_axes(rect(x0 + c * dx, top + r * (ccdf_h + ccdf_gap), w, ccdf_h))
        pcs, pcs1 = spectra[st["population"]]
        draw_ccdf(ax, pcs[pcs > 0], pcs1[pcs1 > 0])
        ax.set_title(st["population"], fontsize=fsize - 2, pad=2)
        ax.text(0.04, 0.05, f"GMP-Cor = {st['gmp_cor']:.1f}\n{st['n_above']} modes > " + r"$\lambda^{scr}_{max}$",
                transform=ax.transAxes, fontsize=fsize - 3, va="bottom")
        ax.tick_params(labelsize=fsize - 3)
        if c == 0:
            ax.set_ylabel("CCDF", fontsize=fsize - 2, labelpad=0)
        if r == nrow - 1 or i + ncol >= n:
            ax.set_xlabel(r"$\lambda$", fontsize=fsize - 2, labelpad=0)
        if i == 0:
            handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, fontsize=fsize - 3, loc="upper right", ncol=3, frameon=False,
               bbox_to_anchor=(0.98, 1 - 0.02 / H), handlelength=1.5)
    fig.text(0.15 / W, 1 - 0.3 / H, "A", fontsize=fsize + 2, weight="bold")

    y_bar = top + nrow * (ccdf_h + ccdf_gap) + 0.1
    ax = fig.add_axes(rect(0.75, y_bar, W - 0.95, bar_h))
    for i, st in enumerate(rows):
        few = st["top_mode_cell_pr"] < FEW_CELL_PR
        ax.bar(i, st["gmp_cor"], width=0.6, color="white" if few else "skyblue", edgecolor="steelblue",
               hatch="///" if few else None, zorder=2)
        ax.scatter(np.full(N_SEEDS, i) + np.linspace(-0.15, 0.15, N_SEEDS), st["gmp_cor_seeds"], s=7,
                   color="black", alpha=0.6, zorder=3)
        ax.text(i + 0.33, st["gmp_cor"], f"{st['gmp_cor']:.1f}", ha="left", va="center", fontsize=fsize - 3)
    ax.set_xticks(np.arange(n))
    ax.set_xticklabels([short(st["population"]) for st in rows], fontsize=fsize - 4)
    ax.set_ylabel("GMP-Cor", fontsize=fsize - 2)
    ax.tick_params(axis="y", labelsize=fsize - 3)
    ax.set_ylim(0, max(max(st["gmp_cor_seeds"] + [st["gmp_cor"]]) for st in rows) * 1.18)
    ax.set_xlim(-0.5, n - 0.3)
    ax.grid(axis="y", alpha=0.3, zorder=0)
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    ax.legend(handles=[Patch(facecolor="skyblue", edgecolor="steelblue", label=f"scramble seed {SEED}"),
                       Patch(facecolor="white", edgecolor="steelblue", hatch="///",
                             label=f"top mode carried by < {FEW_CELL_PR} cells"),
                       Line2D([], [], marker=".", ls="", color="black", label=f"{N_SEEDS} scramble seeds")],
              fontsize=fsize - 3, loc="upper left", framealpha=1)
    fig.text(0.15 / W, 1 - (y_bar - 0.05) / H, "B", fontsize=fsize + 2, weight="bold")

    y_tab = y_bar + bar_h + bar_gap
    ax = fig.add_axes(rect(0.1, y_tab, W - 0.2, tab_h))
    ax.axis("off")
    cols = ["Population", "Barcodes", "Cells", "Median\nUMI/cell", "Median\nrRNA %", "Median\nmRNA/cell",
            "Genes", "Non-zero\n%", "Genes in\n≤3 cells", r"$\lambda^{scr}_{max}$", "Modes\nabove",
            "GMP-Cor", "GMP-Cor\nper gene\n(×10⁻³)", "Top-mode\ncells (PR)"]
    cells = [[st["population"], f"{st['barcodes']:,}", st["cells"], f"{st['median_total_umi']:.0f}",
              f"{100 * st['median_rrna_frac']:.0f}", f"{st['median_mrna_umi']:.0f}", st["genes"],
              f"{100 * st['nonzero']:.1f}", st["genes_le3_cells"], f"{st['lambda_max_scr']:.2f}", st["n_above"],
              f"{st['gmp_cor']:.1f}", f"{1e3 * st['gmp_cor_per_gene']:.1f}", f"{st['top_mode_cell_pr']:.0f}"]
             for st in rows]
    tb = ax.table(cellText=cells, colLabels=cols, loc="upper center", cellLoc="center")
    tb.auto_set_font_size(False)
    tb.set_fontsize(fsize - 4)
    tb.auto_set_column_width(list(range(len(cols))))
    for (r, c), cell in tb.get_celld().items():
        cell.set_linewidth(0.4)
        cell.set_height((head_h if r == 0 else row_h) / tab_h)
        if r == 0:
            cell.set_facecolor("#eeeeee")
    fig.text(0.15 / W, 1 - (y_tab - 0.2) / H, "C", fontsize=fsize + 2, weight="bold")
    fig.text(0.4 / W, 0.08 / H,
             f"Cells: top {TARGET_CELLS} by total UMIs (rRNA included); then rRNA and non-coding features removed; "
             f"genes: top {TARGET_GENES} by mean.\nUMI/cell includes rRNA; mRNA/cell = all coding genes. "
             f"GMP-Cor and spectra: scramble seed {SEED}. PR = cell participation ratio of the top mode.",
             fontsize=fsize - 4, color="dimgray")
    fig.savefig(path_base + ".svg", dpi=300)
    fig.savefig(path_base + ".png", dpi=200)


def main():
    for d in ("figures", "raw", "logs"):
        os.makedirs(os.path.join(OUT, d), exist_ok=True)
    cwd = os.getcwd()
    os.chdir(os.path.join(OLD, "scripts"))  # remove_non_protein_coding_genes reads ../filtered_data
    rows, spectra = [], {}
    try:
        for pop, src in POPS:
            st, pcs, pcs1 = run(pop, src)
            rows.append(st)
            spectra[pop] = (pcs, pcs1)
        check, _, _ = run(*CROSS_CHECK)
    finally:
        os.chdir(cwd)
    base = os.path.join(OUT, "figures", TAG)
    make_figure(rows, spectra, base)
    np.savez(os.path.join(OUT, "raw", TAG + "_eigenvalues.npz"),
             **{f"{p}_empirical": spectra[p][0] for p in spectra}, **{f"{p}_scrambled": spectra[p][1] for p in spectra})
    d = pd.DataFrame([{k: v for k, v in st.items() if k not in ("gmp_cor_seeds", "mode_cell_prs")} for st in rows])
    d.to_csv(os.path.join(OUT, "raw", TAG + ".csv"), index=False)
    with open(os.path.join(OUT, "logs", TAG + ".json"), "w") as fh:
        json.dump(dict(tag=TAG, variant="A2 total-ranked cells, biotype filter after, genes by mean",
                       populations=POPS, target_cells=TARGET_CELLS, umi_max=UMI_MAX, target_genes=TARGET_GENES,
                       headline_seed=SEED, n_seeds=N_SEEDS, few_cell_pr=FEW_CELL_PR, old_library=OLD,
                       eig_dist="old af.get_eig_dist(norm=True, log=False, norm_method='sum', norm_sum=1)",
                       cross_check=dict(population=CROSS_CHECK[0], source=CROSS_CHECK[1], gmp_cor=check["gmp_cor"],
                                        cells=check["cells"], genes=check["genes"]),
                       script=os.path.relpath(__file__, REPO), rows=rows), fh, indent=1)
    pd.set_option("display.width", 250)
    print(d.round(3).to_string(index=False))
    print("cross-check", CROSS_CHECK, check["gmp_cor"], check["cells"], check["genes"])


if __name__ == "__main__":
    main()
