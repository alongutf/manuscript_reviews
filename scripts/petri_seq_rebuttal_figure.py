"""Rebuttal figure for Reviewer #5, comment 2.4a: GMP-Cor on PETRI-seq (split-pool) vs ProBac-seq (droplet).

Panels
  A  PETRI-seq exponential: three independent wild-type cultures, 1 h after dilution from overnight
     (WT_1hr_20220331, WT_1hr_20220527, wt_1hr_20231016; Blattman et al. 2024, GSE229435).
  B  ProBac-seq exponential: adam_matrix_filtered2 (McNulty et al.; Fig. 2 and 3), the published matrix as is.
     It already has the manuscript size, 998 cells x 2007 genes (cells ranked with 16S included, 16S dropped,
     genes by dispersion, dimensions equated to about 1000 x 2000).
  C  PETRI-seq stationary phase: WT_stat_20220331 (the overnight culture the WT_1hr_20220331 cells were
     diluted from) and t4_undil_WT_20210722 (bioreactor culture after it reached stationary phase).
  D  GMP-Cor for all of them.
  E  Cell and gene statistics, including gene detection (genes in <=3 cells and in <5% of cells).

PETRI-seq pipeline (variant A2 of petri_seq_notebook_reproduction.py; see petri_seq_summary_figure.py), at the
manuscript matrix size: top 1000 cells by TOTAL UMIs (rRNA included, as the manuscript ranks with 16S included),
then rRNA/non-coding features removed, top 2000 genes by mean (ties at the cut can leave fewer). No detection
filter is applied. All datasets: old get_eig_dist(norm='sum'), one scramble per call; 10 scramble seeds;
headline value = seed 0.

Outputs: results/petri_seq/{figures,raw,logs}/petri_seq_rebuttal_figure_<stamp>.*
Run from scripts/:  python petri_seq_rebuttal_figure.py
Export the exact matrices used (cells x genes, integer UMIs) to petri-seq_data/, and check that each one
reproduces the GMP-Cor of a figure run:
    python petri_seq_rebuttal_figure.py --export [results/petri_seq/raw/petri_seq_rebuttal_figure_<stamp>.csv]
"""
import importlib.util
import json
import os
import sys
from datetime import datetime

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
OUT = os.path.join(REPO, "results", "petri_seq")
STAMP = datetime.now().strftime("%Y%m%d_%H%M%S")
TAG = "petri_seq_rebuttal_figure_" + STAMP

_argv, sys.argv = sys.argv, sys.argv[:1]  # the summary module parses sys.argv at import
_spec = importlib.util.spec_from_file_location("psf", os.path.join(HERE, "petri_seq_summary_figure.py"))
S = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(S)
sys.argv = _argv

EXP = [("WT_1hr_20220331", "PETRI-seq", "WT, 1 h after dilution (culture 1)"),
       ("WT_1hr_20220527", "PETRI-seq", "WT, 1 h after dilution (culture 2)"),
       ("wt_1hr_20231016", "PETRI-seq", "WT, 1 h after dilution (culture 3)")]
PROBAC = [("adam_matrix_filtered2", "ProBac-seq", "WT exponential (McNulty et al.; Fig. 2)")]
STAT = [("WT_stat_20220331", "PETRI-seq", "WT, overnight stationary phase"),
        ("t4_undil_WT_20210722", "PETRI-seq", "WT, bioreactor, stationary phase")]
N_CELLS, N_GENES, N_REP = 1000, 2000, S.N_SEEDS
S.TARGET_CELLS, S.TARGET_GENES = N_CELLS, N_GENES  # a2_matrix reads these module globals
FEW = S.FEW_CELL_PR
fsize = 10
C_PETRI, C_PROBAC, C_STAT = "skyblue", "#e8a45c", "lightgray"


def spectra(m):
    reps = []
    for seed in range(N_REP):
        np.random.seed(seed)
        pcs, pcs1 = S.old_af.get_eig_dist(m, norm=True, log=False, norm_method="sum", norm_sum=1)
        reps.append((np.asarray(pcs, float), np.asarray(pcs1, float)))
    g = [S.gmp(a, b) for a, b in reps]
    nz = m.sum(1) > 0
    prs = S.mode_prs(m[nz], max(g[0][3], 1))
    det = (m > 0).sum(0)
    return reps[0], dict(gmp_cor=g[0][0], gmp_reps=[x[0] for x in g], n_above=g[0][3], lambda_max_scr=g[0][2],
                         cells_zero_panel=int((~nz).sum()), genes_le3_cells=int((det <= 3).sum()),
                         genes_lt5pct=int((det < 0.05 * m.shape[0]).sum()),
                         median_gene_detection=float(np.median(det / m.shape[0])),
                         top_mode_cell_pr=prs[0], mode_cell_prs=prs[:g[0][3]])


def run_petri(pop, platform, label):
    src = "csv" if os.path.exists(os.path.join(S.CSV_DIR, pop + ".csv")) else "mtx"
    m, st = S.a2_matrix(S.read_pop(pop, src))
    spec, res = spectra(m)
    st.update(dataset=pop, platform=platform, condition=label, **res)
    return st, spec


def run_probac(name, platform, label):
    d = pd.read_csv(os.path.join(REPO, "data_for_paper", name + ".csv"), index_col=0)
    m = d.to_numpy(float)
    spec, res = spectra(m)
    st = dict(dataset=name, platform=platform, condition=label, barcodes=int(d.shape[0]), cells=int(m.shape[0]),
              genes=int(m.shape[1]), median_mrna_umi=float(np.median(m.sum(1))), nonzero=float((m > 0).mean()),
              median_rrna_frac=None, **res)
    return st, spec


def ccdf_panel(ax, st, spec, title, ylabel, xlabel):
    pcs, pcs1 = spec
    S.draw_ccdf(ax, pcs[pcs > 0], pcs1[pcs1 > 0])
    ax.set_title(title, fontsize=fsize - 2.5, pad=2)
    ax.text(0.04, 0.05, f"GMP-Cor = {st['gmp_cor']:.1f}\n{st['median_mrna_umi']:.0f} mRNA/cell",
            transform=ax.transAxes, fontsize=fsize - 3, va="bottom")
    ax.tick_params(labelsize=fsize - 3)
    if ylabel:
        ax.set_ylabel("CCDF", fontsize=fsize - 2, labelpad=0)
    if xlabel:
        ax.set_xlabel(r"$\lambda$", fontsize=fsize - 2, labelpad=0)


def make_figure(groups, path_base):
    plt.close("all")
    W, H = 7.5, 9.6
    fig = plt.figure(figsize=(W, H))

    def rect(x, y, w, h):
        return [x / W, 1 - (y + h) / H, w / W, h / H]

    w, h, x0, dx = 1.9, 1.6, 0.62, 2.37
    titles = {"WT_1hr_20220331": "Culture 1 (2022-03-31)", "WT_1hr_20220527": "Culture 2 (2022-05-27)",
              "wt_1hr_20231016": "Culture 3 (2023-10-16)", "adam_matrix_filtered2": "McNulty et al. (Fig. 2)",
              "WT_stat_20220331": "Overnight culture", "t4_undil_WT_20210722": "Bioreactor culture"}
    short = {"WT_1hr_20220331": "PETRI-seq\nexp. 1", "WT_1hr_20220527": "PETRI-seq\nexp. 2",
             "wt_1hr_20231016": "PETRI-seq\nexp. 3", "adam_matrix_filtered2": "ProBac-seq\nexp.",
             "WT_stat_20220331": "PETRI-seq\nstat. 1", "t4_undil_WT_20210722": "PETRI-seq\nstat. 2"}
    (exp, exp_sp), (pb, pb_sp), (stat, stat_sp) = groups
    slots = [(0, c, st, sp) for c, (st, sp) in enumerate(zip(exp, exp_sp))] + \
            [(1, 0, pb[0], pb_sp[0])] + [(1, 1 + c, st, sp) for c, (st, sp) in enumerate(zip(stat, stat_sp))]
    ys = [0.45, 2.75]
    fig.text(0.1 / W, 1 - (ys[0] - 0.3) / H, "A  PETRI-seq, exponential: three independent cultures",
             fontsize=fsize - 1, weight="bold", va="center")
    fig.text(0.1 / W, 1 - (ys[1] - 0.3) / H, "B  ProBac-seq, exponential", fontsize=fsize - 1, weight="bold",
             va="center")
    fig.text((x0 + dx - 0.5) / W, 1 - (ys[1] - 0.3) / H, "C  PETRI-seq, stationary (very low mRNA counts)",
             fontsize=fsize - 1, weight="bold", va="center")
    for r, c, st, sp in slots:
        ax = fig.add_axes(rect(x0 + c * dx, ys[r], w, h))
        ccdf_panel(ax, st, sp, titles[st["dataset"]], c == 0 or (r == 1 and c == 1), True)
        if r == 0 and c == 0:
            handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, fontsize=fsize - 3, loc="upper right", ncol=3, frameon=False,
               bbox_to_anchor=(0.98, 1 - 0.02 / H), handlelength=1.5)

    # D: GMP-Cor bars
    yb = ys[1] + h + 0.7
    fig.text(0.1 / W, 1 - (yb - 0.25) / H, "D", fontsize=fsize - 1, weight="bold", va="center")
    ax = fig.add_axes(rect(x0, yb, W - x0 - 0.2, 1.5))
    order = exp + pb + stat
    for i, st in enumerate(order):
        col = C_PETRI if st in exp else C_PROBAC if st in pb else C_STAT
        ax.bar(i, st["gmp_cor"], width=0.6, color=col, edgecolor="dimgray", hatch="///" if st in stat else None,
               zorder=2)
        ax.scatter(i + np.linspace(-0.15, 0.15, N_REP), st["gmp_reps"], s=6, color="black", alpha=0.6, zorder=3)
        ax.text(i + 0.33, st["gmp_cor"], f"{st['gmp_cor']:.1f}", ha="left", va="center", fontsize=fsize - 3.5)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([short[st["dataset"]] for st in order], fontsize=fsize - 3.5)
    ax.set_ylabel("GMP-Cor", fontsize=fsize - 2)
    ax.tick_params(axis="y", labelsize=fsize - 3)
    ax.set_xlim(-0.5, len(order) - 0.2)
    ax.set_ylim(0, max(max(st["gmp_reps"] + [st["gmp_cor"]]) for st in order) * 1.2)
    ax.grid(axis="y", alpha=0.3, zorder=0)
    ax.legend(handles=[Patch(facecolor=C_PETRI, edgecolor="dimgray", label="PETRI-seq exponential"),
                       Patch(facecolor=C_PROBAC, edgecolor="dimgray", label="ProBac-seq exponential"),
                       Patch(facecolor=C_STAT, edgecolor="dimgray", hatch="///", label="PETRI-seq stationary"),
                       Line2D([], [], marker=".", ls="", color="black", label=f"{N_REP} scrambles")],
              fontsize=fsize - 4, loc="upper right", framealpha=1)

    # E: table
    yt = yb + 1.5 + 0.75
    fig.text(0.1 / W, 1 - (yt - 0.2) / H, "E", fontsize=fsize - 1, weight="bold", va="center")
    th = 0.45 + 0.2 * len(order)
    ax = fig.add_axes(rect(0.1, yt, W - 0.2, th))
    ax.axis("off")
    cols = ["Dataset", "Platform", "Cells", "Genes", "Median\nmRNA UMI\nper cell", "Non-zero\n%",
            "Genes in\n≤3 cells", "Genes in\n<5% of\ncells", "Modes\nabove\nthreshold", "GMP-Cor\n(range)",
            "Cells in\ntop mode\n(PR)"]
    cells = []
    for st in order:
        rng = f"{st['gmp_cor']:.1f} ({min(st['gmp_reps']):.1f}–{max(st['gmp_reps']):.1f})"
        cells.append([st["dataset"], st["platform"], st["cells"], st["genes"], f"{st['median_mrna_umi']:.0f}",
                      f"{100 * st['nonzero']:.1f}", st["genes_le3_cells"], st["genes_lt5pct"], st["n_above"], rng,
                      f"{st['top_mode_cell_pr']:.0f}" if st["n_above"] else "–"])
    tb = ax.table(cellText=cells, colLabels=cols, loc="upper center", cellLoc="center")
    tb.auto_set_font_size(False)
    tb.set_fontsize(fsize - 4.5)
    tb.auto_set_column_width(list(range(len(cols))))
    for (r, c), cell in tb.get_celld().items():
        cell.set_linewidth(0.4)
        cell.set_height((0.45 if r == 0 else 0.2) / th)
        if r == 0:
            cell.set_facecolor("#eeeeee")
    fig.text(0.3 / W, 0.12 / H,
             f"PETRI-seq: top {N_CELLS} cells by total UMIs (rRNA included), rRNA and non-coding features removed, top "
             f"{N_GENES} genes by mean (ties can leave fewer).\nProBac-seq: the published matrix of Fig. 2 (998 cells x "
             f"2,007 genes). GMP-Cor: scramble 1; range over {N_REP} scrambles.",
             fontsize=fsize - 4.5, color="dimgray")
    fig.savefig(path_base + ".svg", dpi=300)
    fig.savefig(path_base + ".png", dpi=200)


DATA_OUT = os.path.join(REPO, "petri-seq_data")


def export_matrices(check_csv=None):
    """Write the figure's matrices to petri-seq_data/<dataset>.csv (rows = cells, columns = genes, as in
    data_for_paper/) and verify that GMP-Cor (scramble seed 0) recomputed from each saved file matches check_csv."""
    os.makedirs(DATA_OUT, exist_ok=True)
    ref = pd.read_csv(check_csv).set_index("dataset") if check_csv else None
    cwd = os.getcwd()
    os.chdir(os.path.join(S.OLD, "scripts"))
    rows = []
    try:
        for (pop, platform, label), kind in [(x, "petri") for x in EXP + STAT] + [(x, "probac") for x in PROBAC]:
            out = os.path.join(DATA_OUT, pop + ".csv")
            if kind == "petri":
                src = "csv" if os.path.exists(os.path.join(S.CSV_DIR, pop + ".csv")) else "mtx"
                names = {}
                m, st = S.a2_matrix(S.read_pop(pop, src), names_out=names)
                df = pd.DataFrame(m.astype(int), index=names["cells"], columns=names["genes"])
                source = f"GSE229435 ({src}); top {N_CELLS} cells by total UMIs incl. rRNA; coding genes; top {N_GENES} by mean"
            else:
                df = pd.read_csv(os.path.join(REPO, "data_for_paper", pop + ".csv"), index_col=0)
                source = "data_for_paper/" + pop + ".csv, unchanged (Fig. 2 matrix)"
            df.index.name = None
            df.to_csv(out)
            back = pd.read_csv(out, index_col=0).to_numpy(float)
            np.random.seed(0)
            pcs, pcs1 = S.old_af.get_eig_dist(back, norm=True, log=False, norm_method="sum", norm_sum=1)
            g = S.gmp(np.asarray(pcs, float), np.asarray(pcs1, float))[0]
            r = dict(file=os.path.basename(out), platform=platform, condition=label, cells=df.shape[0],
                     genes=df.shape[1], median_panel_umi_per_cell=float(np.median(back.sum(1))),
                     nonzero_pct=round(100 * float((back > 0).mean()), 2), gmp_cor_seed0=round(g, 3), source=source)
            if ref is not None:
                fg = float(ref.loc[pop, "gmp_cor"])
                r["figure_gmp_cor"] = round(fg, 3)
                r["match"] = bool(abs(fg - g) < 1e-6)
            rows.append(r)
            print(r, flush=True)
    finally:
        os.chdir(cwd)
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(DATA_OUT, "datasets.csv"), index=False)
    return t


def main():
    for d in ("figures", "raw", "logs"):
        os.makedirs(os.path.join(OUT, d), exist_ok=True)
    cwd = os.getcwd()
    os.chdir(os.path.join(S.OLD, "scripts"))  # remove_non_protein_coding_genes reads ../filtered_data
    groups = []
    try:
        for runner, spec in ((run_petri, EXP), (run_probac, PROBAC), (run_petri, STAT)):
            rows, specs = [], []
            for args in spec:
                st, sp = runner(*args)
                print({k: v for k, v in st.items() if k not in ("gmp_reps", "mode_cell_prs")}, flush=True)
                rows.append(st)
                specs.append(sp)
            groups.append((rows, specs))
    finally:
        os.chdir(cwd)
    base = os.path.join(OUT, "figures", TAG)
    make_figure(groups, base)
    allrows = [st for rows, _ in groups for st in rows]
    np.savez(os.path.join(OUT, "raw", TAG + "_eigenvalues.npz"),
             **{f"{st['dataset']}_{k}": v for rows, specs in groups for st, sp in zip(rows, specs)
                for k, v in zip(("empirical", "scrambled"), sp)})
    t = pd.DataFrame([{k: v for k, v in st.items() if k not in ("gmp_reps", "mode_cell_prs")} for st in allrows])
    t["gmp_cor_min"] = [min(st["gmp_reps"]) for st in allrows]
    t["gmp_cor_max"] = [max(st["gmp_reps"]) for st in allrows]
    t["gmp_cor_per_gene"] = t["gmp_cor"] / t["genes"]
    t.to_csv(os.path.join(OUT, "raw", TAG + ".csv"), index=False)
    with open(os.path.join(OUT, "logs", TAG + ".json"), "w") as fh:
        json.dump(dict(tag=TAG, exp=EXP, probac=PROBAC, stat=STAT, n_cells=N_CELLS, n_genes=N_GENES, n_rep=N_REP,
                       umi_max=S.UMI_MAX, few_cell_pr=FEW, old_library=S.OLD,
                       script=os.path.relpath(__file__, REPO), rows=allrows), fh, indent=1, default=float)
    pd.set_option("display.width", 250)
    print(t[["dataset", "cells", "genes", "median_mrna_umi", "nonzero", "genes_le3_cells", "genes_lt5pct", "n_above",
             "gmp_cor", "gmp_cor_min", "gmp_cor_max", "gmp_cor_per_gene", "top_mode_cell_pr"]].round(3).to_string(index=False))


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--export":
        export_matrices(sys.argv[2] if len(sys.argv) > 2 else None)
    else:
        main()
