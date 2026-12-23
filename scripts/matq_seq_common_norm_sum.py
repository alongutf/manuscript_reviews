"""MATQ-seq GMP-Cor with one common norm_sum in all four growth phases (log1p, no regression; 800 genes). Post hoc.

The figure scales each phase to its own median reads per cell (58,623-232,831). Here every phase gets the same value:
1e4, 1e5 and 1e6 (common conventions), the lowest and highest phase median, and the median over all 370 cells.
Input: matq-seq_data/*.csv. The same scrambles (seed) are used for every norm_sum, so differences are not scramble noise.
gmp_min/max: range over 10 single scrambles. Outputs: results/matq_seq/{raw,logs}/matq_seq_common_norm_sum_<stamp>.*
"""
import json, os
from datetime import datetime
from multiprocessing import Pool
import matq_seq_gmp_cor as M
import numpy as np
import pandas as pd

FILES = {"EEP": "EEP_early_exponential", "MEP": "MEP_mid_exponential", "LEP": "LEP_late_exponential", "ESP": "ESP_early_stationary"}
N_SCR, SEED = 1000, 20261229
X = {p: pd.read_csv(os.path.join(M.REPO, "matq-seq_data", f + ".csv"), index_col=0).values.astype(float) for p, f in FILES.items()}
MED = {p: float(np.median(x.sum(1))) for p, x in X.items()}
COMMON = {"1e4": 1e4, "lowest median": min(MED.values()), "1e5": 1e5, "all-cell median": float(np.median(np.concatenate([x.sum(1) for x in X.values()]))),
          "highest median": max(MED.values()), "1e6": 1e6}


def job(a):
    p, lab = a
    ns = MED[p] if lab == "own median (figure)" else COMMON[lab]
    m = M.z(np.log1p(M.normalise(X[p]) * ns))
    r, w, _, mx = M.gmp(m, N_SCR, np.random.default_rng([SEED, list(X).index(p)]))
    g = [np.clip(w - t, 0, None).sum() for t in mx[:10]]
    return dict(phase=p, setting=lab, norm_sum=ns, gmp_min=min(g), gmp_max=max(g), **r)


if __name__ == "__main__":
    labs = ["own median (figure)"] + list(COMMON)
    with Pool(4) as pool:
        t = pd.DataFrame(pool.map(job, [(p, l) for l in labs for p in X], chunksize=1))
    ts = datetime.now().strftime("%Y%m%d_%H%M%S"); tag = f"matq_seq_common_norm_sum_{ts}"
    t.to_csv(os.path.join(M.OUT, "raw", tag + ".csv"), index=False)
    json.dump(dict(timestamp=ts, script="scripts/matq_seq_common_norm_sum.py", post_hoc=True, parameters=dict(n_scrambles=N_SCR, seed=SEED, common=COMMON, own_median=MED),
                   results=json.loads(t.to_json(orient="records"))), open(os.path.join(M.OUT, "logs", tag + ".json"), "w"), indent=1)
    print({k: round(v, 1) for k, v in COMMON.items()})
    for v in ("gmp_cor", "gmp_min", "gmp_max", "p", "top_mode_cells", "n_modes"):
        print("\n" + v + "\n" + t.pivot(index="setting", columns="phase", values=v).loc[labs, list(X)].round(3 if v == "p" else 1).to_string())
    print(tag)
