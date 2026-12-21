"""Ranking cells by total UMIs (rRNA included) vs by mRNA in PETRI-seq 2024 (Reviewer #5, 2.4a).

The manuscript ranked cells by total counts with 16S included. The same comparison for the
manuscript samples is already in documents/first_revision/analyses/gmp_cor_provenance_analysis.md section 9 (Spearman
total vs mRNA 0.54-0.62; top-1000 overlap 49-67%; mRNA recovery 0.83-0.91), so it is NOT rerun
here. This script computes the same metrics for the PETRI-seq populations, ranked over all
barcodes (no mRNA-based pre-filter), N = 1000 as in section 9.3:
  - Spearman between per-cell total and mRNA counts, and between rRNA and mRNA;
  - overlap of the top-N cells by total and by mRNA;
  - mRNA recovery = mean mRNA of top-N by total / mean mRNA of top-N by mRNA (section 9.4);
  - mRNA content of the top-N by total: median, 5th percentile, cells with < 10 mRNA UMIs.

Outputs: results/petri_seq/{raw,logs}/petri_seq_rrna_ranking_check_<stamp>.*
Run from scripts/:  python petri_seq_rrna_ranking_check.py
"""
import json
import os
import sys
from datetime import datetime

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, REPO)
import src.data_functions as data_func  # noqa: E402

OLD_DATA = r"C:\Users\owner\Documents\Projects\rnaseq_correlations\data"
OUT = os.path.join(REPO, "results", "petri_seq")
STAMP = datetime.now().strftime("%Y%m%d_%H%M%S")
TAG = "petri_seq_rrna_ranking_check_" + STAMP
PETRI = ["WT_1hr_20220331", "d1_1hr_1_20220807", "metG_pre_20231016", "t1_20min_WT_20210722",
         "tet1hr_20230919", "metG_amp_20231016", "wt_amp_20231016", "WT_stat_20220331"]
N_TOP = 1000  # as in gmp_cor_provenance_analysis.md section 9.3


def stats(label, kind, rrna, mrna, n_top, pool=None):
    tot = rrna + mrna
    idx = np.arange(len(tot)) if pool is None else np.where(pool)[0]
    top_tot = idx[np.argsort(-tot[idx], kind="stable")[:n_top]]
    top_mrna = idx[np.argsort(-mrna[idx], kind="stable")[:n_top]]
    r = spearmanr(rrna[idx], mrna[idx]).correlation
    r_tot = spearmanr(tot[idx], mrna[idx]).correlation
    p5_tot, p5_mrna = np.percentile(mrna[top_tot], 5), np.percentile(mrna[top_mrna], 5)
    return dict(dataset=label, kind=kind, barcodes=len(tot), ranked_pool=len(idx), n_top=n_top,
                rrna_fraction_pool=float(rrna[idx].sum() / tot[idx].sum()),
                spearman_total_mrna=float(r_tot), spearman_rrna_mrna=float(r),
                mrna_recovery=float(mrna[top_tot].mean() / mrna[top_mrna].mean()),
                top_overlap=float(len(np.intersect1d(top_tot, top_mrna)) / n_top),
                mrna_median_top_by_total=float(np.median(mrna[top_tot])),
                mrna_median_top_by_mrna=float(np.median(mrna[top_mrna])),
                mrna_p5_top_by_total=float(p5_tot), mrna_p5_top_by_mrna=float(p5_mrna),
                p5_ratio=float(p5_tot / p5_mrna) if p5_mrna > 0 else np.nan,
                cells_lt10_mrna_top_by_total=int((mrna[top_tot] < 10).sum()))


def main():
    for d in ("raw", "logs"):
        os.makedirs(os.path.join(OUT, d), exist_ok=True)
    rows = []
    for pop in PETRI:
        a = data_func.read_from_csv(os.path.join(OLD_DATA, "tavazoee_2024", pop + ".csv"))
        m, v = a.m.astype(float), np.asarray(a.var_names)
        is_r = v == "rRNA"
        rows.append(stats(pop, "PETRI-seq 2024", m[:, is_r].sum(1), m[:, ~is_r].sum(1), N_TOP))
        print(rows[-1], flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(os.path.join(OUT, "raw", TAG + ".csv"), index=False)
    with open(os.path.join(OUT, "logs", TAG + ".json"), "w") as fh:
        json.dump(dict(tag=TAG, petri=PETRI, n_top=N_TOP,
                       manuscript_reference="documents/first_revision/analyses/gmp_cor_provenance_analysis.md section 9",
                       script=os.path.relpath(__file__, REPO), rows=rows), fh, indent=1)
    pd.set_option("display.width", 250)
    print(d.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
