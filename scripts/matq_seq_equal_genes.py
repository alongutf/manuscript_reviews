"""MATQ-seq GMP-Cor with equal gene numbers (GMP-Cor grows with the number of genes). Post hoc.

  filter5pct : genes in >=5% of cells, as in the figures; gene number differs (baseline)
  shared     : MATQ-seq only, the genes that pass the 5% filter in all four phases (identical panel)
  top800     : every data set, 800 genes with the highest mean normalised expression, no detection filter
  top800_det : top 800 among genes passing the 5% filter; data sets with fewer than 800 are left out
All matrices have 91 cells (random draws). Outputs: results/matq_seq/{raw,logs}/matq_seq_equal_genes_<stamp>.*
"""
import json, os
from datetime import datetime
from multiprocessing import Pool
import matq_seq_gmp_cor as M
import matq_seq_technical_checks as C
import numpy as np
import pandas as pd

N_CELLS, N_TOP, DRAWS, N_PERM, SEED = 91, 800, 12, 60, 20261226
G = {}


def init(g):
    G.update(g)


def job(a):
    name, d = a
    x, lim, shared = G[name]
    rng = np.random.default_rng([SEED, list(G).index(name), d])
    x = x[rng.choice(len(x), N_CELLS, replace=False)]
    det = (x > lim).mean(0) >= M.MIN_FRAC
    mean = M.normalise(x).mean(0)
    top = np.zeros(det.size, bool); top[np.argsort(-mean)[:N_TOP]] = True
    td = np.zeros(det.size, bool); td[np.argsort(-np.where(det, mean, -1))[:N_TOP]] = True
    out = []
    for nm, s in (("filter5pct", det), ("shared", shared), ("top800", top & (mean > 0)), ("top800_det", td if det.sum() >= N_TOP else None)):
        if s is None:
            continue
        c = x[:, s]; c = c[c.sum(1) > 0]
        for scale, m in (("linear", M.normalise(c)), ("log_resid", C.logres(c, lim))):
            r = M.gmp(M.z(m), N_PERM, rng)[0]
            out.append(dict(dataset=name, draw=d, panel=nm, scale=scale, **r))
    return out


if __name__ == "__main__":
    k, meta, _ = M.load_matq()
    pas = {p: M.matq_matrix(k, meta, p, "primary")[0].columns for p in M.PHASES}
    common = k.columns.isin(set.intersection(*(set(v) for v in pas.values())))
    g = {p: (k.loc[(meta.phase == p) & ~meta.outlier].values.astype(float), M.DETECT_READS, common) for p in M.PHASES}
    for lab, f, _ in M.REFERENCES:
        d = pd.read_csv(os.path.join(M.REPO, f), index_col=0)
        g[lab] = ((d.drop(columns=M.EXPIRA_DROP) if "Expira" in f else d).values.astype(float), 0, None)
    with Pool(M.WORKERS, initializer=init, initargs=(g,)) as pool:
        df = pd.DataFrame(sum(pool.map(job, [(n, d) for n in g for d in range(DRAWS)], chunksize=1), []))
    ts = datetime.now().strftime("%Y%m%d_%H%M%S"); tag = f"matq_seq_equal_genes_{ts}"
    df.to_csv(os.path.join(M.OUT, "raw", tag + ".csv"), index=False)
    txt = f"shared MATQ-seq genes: {int(common.sum())}\n"
    for v in ("n_genes", "gmp_cor", "gmp_cor_wide", "top_mode_cells"):
        txt += f"\nmedian {v}\n" + df.pivot_table(index="dataset", columns=["scale", "panel"], values=v, aggfunc="median").loc[list(g)].round(1).to_string() + "\n"
    open(os.path.join(M.OUT, "raw", tag + ".txt"), "w").write(txt)
    json.dump(dict(timestamp=ts, script="scripts/matq_seq_equal_genes.py", post_hoc=True, parameters=dict(n_cells=N_CELLS, n_top=N_TOP, draws=DRAWS, n_perm=N_PERM, seed=SEED,
              detect_reads_matq=M.DETECT_READS, detect_umi_references=0, min_cell_fraction=M.MIN_FRAC), shared_genes=k.columns[common].tolist()), open(os.path.join(M.OUT, "logs", tag + ".json"), "w"), indent=1)
    print(txt, tag)
