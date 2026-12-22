"""Expira_biorep_t0A: GMP-Cor with the plasmid reporter genes ampr, laci and gfp removed.

The published drop list is exact-case, so the lower-case reporter columns of this one matrix
(ampr, laci, gfp) stayed in the published panel. The reporter columns of the other paper
matrices are correct as they are (authors, 2026-12-21).

Matrix   : data_for_paper/Expira_biorep_t0A_filtered.csv (994 cells x 1997 genes, the published panel)
Variants : A  published panel as is
           B  ampr, laci, gfp removed (all other genes unchanged, no re-selection of the panel)
GMP-Cor  : af.get_eig_dist(norm=True, log=False, norm_method='sum', norm_sum=1), as in the
           published values and scripts/expira_gene_filter.py; one scramble per seed, 10 seeds.

Run from the repo root or scripts/:  python scripts/expira_reporter_drop.py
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
import src.analysis_functions as af  # noqa: E402

PUB = os.path.join(REPO, "data_for_paper", "Expira_biorep_t0A_filtered.csv")
OUT = os.path.join(REPO, "results", "expira_gene_filter")
STAMP = datetime.now().strftime("%Y%m%d_%H%M%S")
TAG = "expira_reporter_drop_" + STAMP
PARAMS = dict(drop=["ampr", "laci", "gfp"], seeds=list(range(10)),
              norm=True, log=False, norm_method="sum", norm_sum=1)


def gmp(m):
    rows = []
    for s in PARAMS["seeds"]:
        np.random.seed(s)
        pcs, pcs1, _ = af.get_eig_dist(m, norm=PARAMS["norm"], log=PARAMS["log"],
                                       norm_method=PARAMS["norm_method"], norm_sum=PARAMS["norm_sum"])
        t = pcs1.max()
        rows.append(dict(seed=s, gmp_cor=float(np.sum(pcs[pcs > t] - t)), n_above=int((pcs > t).sum()),
                         lambda_max=float(pcs.max()), lambda_max_scr=float(t)))
    return pd.DataFrame(rows)


def main():
    for d in ("raw", "logs"):
        os.makedirs(os.path.join(OUT, d), exist_ok=True)
    pub = pd.read_csv(PUB, index_col=0)
    keep = [c for c in pub.columns if c not in PARAMS["drop"]]
    variants = {"A_published_panel": pub, "B_minus_ampr_laci_gfp": pub[keep]}

    share = (pub[PARAMS["drop"]].sum() / pub.values.sum()).round(4).to_dict()
    results, lines = {}, []
    for name, df in variants.items():
        m = df.values.astype(float)
        umis = m.sum(1)
        r = gmp(m)
        results[name] = dict(cells=int(m.shape[0]), genes=int(m.shape[1]),
                             median_umis=float(np.median(umis)), cells_zero_umis=int((umis == 0).sum()),
                             gmp_cor_median=float(r.gmp_cor.median()), gmp_cor_mean=float(r.gmp_cor.mean()),
                             gmp_cor_sd=float(r.gmp_cor.std(ddof=1)),
                             gmp_cor_min=float(r.gmp_cor.min()), gmp_cor_max=float(r.gmp_cor.max()),
                             n_above_median=float(r.n_above.median()),
                             lambda_max=float(r.lambda_max.iloc[0]),
                             lambda_max_scr_median=float(r.lambda_max_scr.median()),
                             per_seed=r.to_dict(orient="list"))
        x = results[name]
        lines.append(f"{name:24s} genes={x['genes']:5d} median_UMIs={x['median_umis']:6.1f} "
                     f"zero-UMI cells={x['cells_zero_umis']:3d}  GMP-Cor median={x['gmp_cor_median']:.2f} "
                     f"(mean {x['gmp_cor_mean']:.2f} +/- {x['gmp_cor_sd']:.2f}, range {x['gmp_cor_min']:.2f}-"
                     f"{x['gmp_cor_max']:.2f})  n_above={x['n_above_median']:.0f}  lambda_max={x['lambda_max']:.2f}  "
                     f"lambda_scr={x['lambda_max_scr_median']:.2f}")

    txt = "\n".join([
        "Expira_biorep_t0A - GMP-Cor with ampr, laci, gfp removed",
        f"run: {STAMP}   script: scripts/expira_reporter_drop.py",
        f"matrix: {os.path.relpath(PUB, REPO)}  ({pub.shape[0]} cells x {pub.shape[1]} genes)",
        f"share of all counts: {share}",
        f"params: {json.dumps(PARAMS)}",
        "",
        *lines,
        "",
    ])
    with open(os.path.join(OUT, "raw", TAG + ".txt"), "w") as f:
        f.write(txt)
    with open(os.path.join(OUT, "logs", TAG + ".json"), "w") as f:
        json.dump(dict(stamp=STAMP, matrix=os.path.relpath(PUB, REPO), params=PARAMS,
                       count_share=share, results=results), f, indent=1)
    print(txt)


if __name__ == "__main__":
    main()
