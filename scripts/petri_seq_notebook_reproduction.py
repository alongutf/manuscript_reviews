"""Reproduce the earlier GMP-Cor analysis of PETRI-seq 2024 in
rnaseq_correlations/scripts/tavazoee_2024_data.ipynb, and find why it gave much higher
GMP-Cor than petri_seq_2024_gmp_cor.py (Reviewer #5, 2.4a).

Notebook pipeline (uses the OLD rnaseq_correlations/src library, imported from there):
  1. read CSV -> AnnMat. The notebook was run out of order (execution counts 2,301,16,232,17,316);
     its final cell looks up 'rRNA', which remove_non_protein_coding_genes removes, so the saved
     plot was made WITHOUT the biotype filter;
  2. filter_by_umi_count(0, 10000, target_cells=800)  -> cells ranked by TOTAL UMIs, rRNA included;
  3. filter_by_mean_expression(target_number=1600)    -> genes by mean (ties at 0 can cut it short);
  4. drop the 'rRNA' feature; old af.get_eig_dist(norm='sum', 1) = ONE scramble, no zero-cell drop;
  5. GMP-Cor = sum(lambda - max scrambled lambda) over lambda > max scrambled lambda.
Variants per population, to isolate each difference:
  A  notebook as plotted (no biotype filter; cells ranked by total UMIs incl. rRNA);
  B  biotype filter applied first (removes rRNA and non-coding genes), so cells are ranked by mRNA;
  C  as B but with the current get_eig_dist (drops empty cells/genes, mean of 10 scrambles);
  A2 cells ranked by total UMIs (rRNA included) as in A, then the biotype filter (removes rRNA and
     non-coding genes) before gene selection - isolates cell ranking from the gene panel.
Optional CLI: python petri_seq_notebook_reproduction.py POP1,POP2 A,A2   (subset of runs)
For each: cells with zero mRNA among those used, median mRNA UMIs, and the cell participation
ratio of the top mode (about 1 = the mode is one cell).

Outputs: results/petri_seq/{raw,logs}/petri_seq_notebook_reproduction_<stamp>.*
Run from scripts/:  python petri_seq_notebook_reproduction.py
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

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
OLD = r"C:\Users\owner\Documents\Projects\rnaseq_correlations"
DATA = os.path.join(OLD, "data", "tavazoee_2024")
OUT = os.path.join(REPO, "results", "petri_seq")
STAMP = datetime.now().strftime("%Y%m%d_%H%M%S")
TAG = "petri_seq_notebook_reproduction_" + STAMP
POPS = ["wt_amp_20231016", "WT_1hr_20220331", "d1_1hr_1_20220807", "metG_pre_20231016",
        "t1_20min_WT_20210722", "WT_stat_20220331", "metG_amp_20231016", "tet1hr_20230919"]
SEED = 0
VARIANTS = [("A notebook", False, "old", False),
            ("A2 total-ranked cells, biotype filter after", False, "old", True),
            ("B mRNA-ranked cells", True, "old", False),
            ("C mRNA-ranked + current get_eig_dist", True, "new", False)]
if len(sys.argv) > 1:  # optional: population list (comma-separated) and variant labels to run
    POPS = sys.argv[1].split(",")
    if len(sys.argv) > 2:
        VARIANTS = [v for v in VARIANTS if v[0].split()[0] in sys.argv[2].split(",")]


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# old library (notebook) and current library, loaded side by side under different names
sys.path.insert(0, OLD)
old_af = load_module("old_af", os.path.join(OLD, "src", "analysis_functions.py"))
old_df = load_module("old_df", os.path.join(OLD, "src", "data_functions.py"))
new_af = load_module("new_af", os.path.join(REPO, "src", "analysis_functions.py"))


def gmp(pcs, pcs1):
    thr = pcs1.max()
    return float(np.sum(pcs[pcs > thr] - thr)), float(pcs.max()), float(thr), int((pcs > thr).sum())


def top_mode_pr(m):
    z = old_af.z_transform(old_af.normalize(m.copy(), method="sum", target_sum=1))
    u, s, _ = np.linalg.svd(z, full_matrices=False)
    return float((u[:, 0] ** 2).sum() ** 2 / (u[:, 0] ** 4).sum()), float(s[0] ** 2 / z.shape[0])


def notebook_matrix(pop, rank_by_mrna, biotype_after_ranking=False):
    amat = old_df.read_from_csv(os.path.join(DATA, pop + ".csv"))
    if biotype_after_ranking:
        # A2: rank cells by TOTAL UMIs (rRNA included), THEN drop non-coding genes (incl. rRNA),
        # then genes by mean. Separates the cell-ranking effect from the gene-panel effect.
        amat.filter_by_umi_count(0, 10000, target_cells=800, plot=False)
        amat = amat.get_filtered_matrix()
        amat = old_df.remove_non_protein_coding_genes(amat)
        amat.reset_filters()
        amat.filter_by_mean_expression(target_number=1600, plot=False)
        return amat.get_filtered_matrix().m.astype(float)
    if rank_by_mrna:
        # cell 4 applied: the biotype filter removes rRNA (and tRNA etc.) BEFORE cells are ranked
        amat = old_df.remove_non_protein_coding_genes(amat)  # needs cwd = rnaseq_correlations/scripts
        amat.reset_filters()
    # otherwise: state of the saved final plot - cell 6 finds 'rRNA', so cell 4 was not applied;
    # cells are ranked by total UMIs with rRNA included
    ir = np.where(amat.var_names == "rRNA")[0]
    amat.filter_by_umi_count(0, 10000, target_cells=800, plot=False)
    amat.filter_by_mean_expression(target_number=1600, plot=False)
    if not rank_by_mrna:
        amat.filtered_var[ir] = False
    return amat.get_filtered_matrix().m.astype(float)


def main():
    for d in ("raw", "logs"):
        os.makedirs(os.path.join(OUT, d), exist_ok=True)
    cwd = os.getcwd()
    os.chdir(os.path.join(OLD, "scripts"))
    rows = []
    try:
        for pop in POPS:
            for variant, rank_mrna, lib, a2 in VARIANTS:
                m = notebook_matrix(pop, rank_mrna, a2)
                mrna = m.sum(1)
                np.random.seed(SEED)
                if lib == "old":
                    pcs, pcs1 = old_af.get_eig_dist(m, norm=True, log=False, norm_method="sum", norm_sum=1)
                else:
                    pcs, pcs1, _ = new_af.get_eig_dist(m, norm=True, log=False, norm_method="sum", norm_sum=1)
                g, lmax, thr, nab = gmp(pcs, pcs1)
                pr, l1 = top_mode_pr(m[mrna > 0])
                rows.append(dict(population=pop, variant=variant, cells=m.shape[0], genes=m.shape[1],
                                 cells_zero_mrna=int((mrna == 0).sum()), median_mrna=float(np.median(mrna)),
                                 nonzero=float((m > 0).mean()), lambda_max=lmax, lambda_max_scr=thr,
                                 n_above=nab, gmp_cor=g, top_mode_cell_pr=pr))
                print(rows[-1], flush=True)
    finally:
        os.chdir(cwd)
    d = pd.DataFrame(rows)
    d.to_csv(os.path.join(OUT, "raw", TAG + ".csv"), index=False)
    with open(os.path.join(OUT, "logs", TAG + ".json"), "w") as fh:
        json.dump(dict(tag=TAG, populations=POPS, variants=[v[0] for v in VARIANTS], seed=SEED, old_library=OLD,
                       notebook=os.path.join(OLD, "scripts", "tavazoee_2024_data.ipynb"),
                       script=os.path.relpath(__file__, REPO), rows=rows), fh, indent=1)
    pd.set_option("display.width", 250)
    print(d.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
