"""GMP-Cor on MATQ-seq (plate-based, one cell per well) - Reviewer #5, comment 2.4.

Data: improved MATQ-seq, Salmonella Typhimurium SL1344, four growth phases, 96 cells each
(Homberger et al. 2023, mBio 14:e0355722; GEO GSE218632). Read counts, no UMIs.
  EEP OD 0.1, MEP OD 0.3, LEP OD 1.0, ESP OD 2.0; 24 cells of every phase in each library set I-IV.

Inputs (gitignored)
  data/external/MATQ_seq_GSE218632/raw/GSE218632_sc_counts.tsv.gz    features x cells
  data/external/MATQ_seq_GSE218632/raw/GSE218632_gsm_metadata.txt    GEO sample records
  data_for_paper/*.csv, petri-seq_data/*.csv                         references, cells x genes

Primary pipeline (fixed before any GMP-Cor value was seen)
  cells : authors' rule - drop cells whose number of detected features (> 5 reads, all RNA classes) is more
          than 2 SD from the phase mean (14 cells; their 15th, chosen by eye on a PCA, is not identified).
  genes : rRNA/tRNA/sRNA removed; genes with > 5 reads (authors' detection limit) in >= 5% of the cells.
  metric: as src.analysis_functions.get_eig_dist: sum normalisation, z-score per gene, eigenvalues of the
          correlation matrix; GMP-Cor = sum of (lambda - T) over lambda > T, T = mean largest eigenvalue of
          the column-scrambled matrix. p = permutation p-value of the largest eigenvalue.
Variants change one choice at a time (see VARIANTS). References are drawn to the same number of cells and use
the same >= 5% rule with detection = at least 1 UMI.

Outputs: results/matq_seq/{raw,logs}/matq_seq_gmp_cor_<stamp>.*    (figure: matq_seq_gmp_cor_figure.py)
Run from any directory, env rnaseq_correlations:  python matq_seq_gmp_cor.py
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"          # one thread per worker process
import contextlib
import hashlib
import io
import json
import re
import sys
import time
from datetime import datetime
from multiprocessing import Pool

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
RAW = os.path.join(REPO, "data", "external", "MATQ_seq_GSE218632", "raw")
COUNTS = os.path.join(RAW, "GSE218632_sc_counts.tsv.gz")
META = os.path.join(RAW, "GSE218632_gsm_metadata.txt")
OUT = os.path.join(REPO, "results", "matq_seq")

PHASES = ["EEP", "MEP", "LEP", "ESP"]
DETECT_READS = 5
MIN_FRAC = 0.05
N_PERM_MAIN, N_PERM_VAR, N_PERM_REF = 1000, 200, 100
N_REF_DRAWS = 20
N_THIN = 10
THIN_QUANTILE = 0.10
N_PANEL = 900                     # matched-panel variant: top genes by mean
WORKERS = 10
SEED = 20261223

# Non-coding features that the "rna<N>" / STnc / StyR / sRNA prefixes do not catch.
NC_PREFIX = r"^(rna\d+$|STnc|StyR|sRNA|tRNA|rRNA)"
NC_NAMES = """4.5S|6S RNA|AmgR|ArcZ|ChiX|CpxQ|CsrB|CsrC|CyaR|DapZ|DsrA|FnrS|GcvB|GlmY|GlmZ|InvR|InvS|IsrA|IsrB|IsrC|
IsrD|IsrF|IsrG|IsrH-1|IsrH-2|IsrI|IsrJ|IsrK|IsrL|IsrM|IsrN|IsrO|IsrP|IsrQ|IstR|MgrR|MicA|MicC|MicF|MicL|NarS|OmrA|OmrB|
OppX|OxyS|PinT|RaiZ|RdlD|RdlE|RnpB|RprA|RseX|RybB|RydB|RydC|RyfA|RyfD|RyhB-1|RyhB-2|RyjB|Sar|SdhX|SdsR|SgrS|SibA|SibC|
SibD|Spot42|SraC|SraF|SraG|SroA|SroC|SroD|SroG|SymR|tmRNA|tp2|tpke11|tpke70""".replace("\n", "").split("|")

VARIANTS = {
    "primary": "authors' detection (>5 reads in >=5% of cells), sum normalisation",
    "detect_gt0": "genes with >0 reads in >=5% of cells",
    "zero_le5": "counts <=5 set to 0 before normalisation (index-hopping background)",
    "log": "log1p after normalising to the median depth",
    "rank": "gene ranks across cells (Spearman) after sum normalisation",
    "thinned": f"cells thinned to one depth ({THIN_QUANTILE:.0%} quantile of the phase); mean of {N_THIN} draws",
    "within_set": "z-score and scramble within each library set (removes set effects)",
    "panel": f"top {N_PANEL} genes by mean among the primary genes",
    "all_cells": "no cell filter (96 cells)",
    "drop_I": "library set I left out", "drop_II": "set II left out",
    "drop_III": "set III left out", "drop_IV": "set IV left out",
}

REFERENCES = [  # label, file, group; valid matrices per condition only
    ("Exponential 1 (ProBac)", "data_for_paper/Expira_biorep_t0A_filtered.csv", "Exponential"),
    ("Exponential 2 (ProBac)", "data_for_paper/adam_matrix_filtered2.csv", "Exponential"),
    ("Reg-Arrest 1 (ProBac)", "data_for_paper/sample_2b_filtered.csv", "Reg-Arrest"),
    ("Reg-Arrest 2 (ProBac)", "data_for_paper/sample_13b_filtered.csv", "Reg-Arrest"),
    ("Reg-Arrest 3 (ProBac)", "data_for_paper/sample_15b_filtered.csv", "Reg-Arrest"),
    ("Dis-Arrest 1 (ProBac)", "data_for_paper/sample_13a_filtered.csv", "Dis-Arrest"),
    ("Dis-Arrest 2 (ProBac)", "data_for_paper/sample_15a_filtered.csv", "Dis-Arrest"),
    ("Exponential 1 (PETRI)", "petri-seq_data/WT_1hr_20220331.csv", "PETRI-seq"),
    ("Exponential 2 (PETRI)", "petri-seq_data/WT_1hr_20220527.csv", "PETRI-seq"),
    ("Exponential 3 (PETRI)", "petri-seq_data/wt_1hr_20231016.csv", "PETRI-seq"),
]
EXPIRA_DROP = ["ampr", "laci", "gfp"]


# ---------------------------------------------------------------- numerics
def normalise(m):
    s = m.sum(1, keepdims=True)
    return np.divide(m, s, out=np.zeros_like(m), where=s > 0)


def z(m):
    s = m.std(0)
    return np.divide(m - m.mean(0), s, out=np.zeros_like(m), where=s > 0)


def spectrum(m, vectors=False):
    """Non-zero eigenvalues of the gene correlation matrix, through the cells x cells Gram matrix."""
    g = m @ m.T / m.shape[0]
    return np.linalg.eigh(g) if vectors else np.linalg.eigvalsh(g)


def scramble(m, rng, sets=None):
    if sets is None:
        return rng.permuted(m, axis=0)
    out = np.empty_like(m)
    for s in np.unique(sets):
        i = np.flatnonzero(sets == s)
        out[i] = rng.permuted(m[i], axis=0)
    return out


def gmp(m, n_perm, rng, sets=None):
    """m: z-scored cells x genes."""
    w, v = spectrum(m, True)
    mx = np.array([spectrum(scramble(m, rng, sets))[-1] for _ in range(n_perm)])
    t = mx.mean()
    above = w > t
    pr = 1 / (v ** 4).sum(0)                              # cells carrying each mode
    wide = above & (pr >= max(5, 0.05 * m.shape[0]))
    val = float((w - t)[above].sum())
    return dict(n_cells=m.shape[0], n_genes=m.shape[1], gmp_cor=val, gmp_cor_wide=float((w - t)[wide].sum()),
                gmp_cor_per_1000_genes=1000 * val / m.shape[1], n_modes=int(above.sum()),
                lambda_max=float(w[-1]), threshold=float(t), excess_ratio=float(w[-1] / t),
                p=float((1 + (mx >= w[-1]).sum()) / (1 + n_perm)), top_mode_cells=float(pr[-1])), w, v, mx


# ---------------------------------------------------------------- data
def load_matq():
    c = pd.read_csv(COUNTS, sep="\t", index_col=0)
    c.columns = [x.replace("_R1_001", "") for x in c.columns]
    rec = []
    with open(META) as fh:
        for s in fh.read().split("^SAMPLE")[1:]:
            rec.append((re.search(r"Sample_title = (\S+)", s)[1], re.search(r"condition: (\S+)", s)[1]))
    meta = pd.DataFrame(rec, columns=["cell", "phase"]).set_index("cell")
    assert set(meta.index) == set(c.columns)
    meta = meta.loc[c.columns]
    meta["set"] = [x.split("_")[0] for x in meta.index]
    nc = c.index.str.match(NC_PREFIX) | c.index.isin(NC_NAMES)
    meta["features_gt5"] = (c > DETECT_READS).sum()
    g = meta.groupby("phase")["features_gt5"]
    dev = (meta["features_gt5"] - g.transform("mean")) / g.transform("std")
    meta["outlier"] = dev.abs() > 2
    k = c.loc[~nc]
    meta["total_reads"], meta["coding_reads"] = c.sum(), k.sum()
    meta["coding_genes_gt5"], meta["coding_genes_gt0"] = (k > DETECT_READS).sum(), (k > 0).sum()
    return k.T, meta, list(c.index[nc])


def matq_matrix(k, meta, phase, variant):
    keep = (meta["phase"] == phase) if phase != "all" else pd.Series(True, index=meta.index)
    if variant != "all_cells":
        keep &= ~meta["outlier"]
    if variant.startswith("drop_"):
        keep &= meta["set"] != variant[5:]
    x, sets = k.loc[keep], meta.loc[keep, "set"].values
    lim = 0 if variant == "detect_gt0" else DETECT_READS
    x = x.loc[:, (x > lim).mean(0) >= MIN_FRAC]
    if variant == "zero_le5":
        x = x.where(x > DETECT_READS, 0)
    if variant == "panel":
        x = x.iloc[:, normalise(x.values.astype(float)).mean(0).argsort()[::-1][:N_PANEL]]
    return x, sets


def thin(x, depth, rng):
    x = x[x.sum(1) >= depth]
    return np.array([rng.multivariate_hypergeometric(r, depth, method="marginals") for r in x]).astype(float)


def drop_empty(m):
    m = m[:, (m > 0).any(0)]
    return m[(m > 0).any(1)]


# ---------------------------------------------------------------- jobs
def run_job(job):
    kind, name, variant, seed = job
    rng = np.random.default_rng([SEED, seed])
    if kind == "matq":
        x, sets = matq_matrix(G["k"], G["meta"], name, variant)
        n_perm = N_PERM_MAIN if variant == "primary" else N_PERM_VAR
        cnt = x.values
        if variant == "thinned":
            depth = int(np.quantile(cnt.sum(1), THIN_QUANTILE))
            reps = []
            for _ in range(N_THIN):
                m = drop_empty(thin(cnt, depth, rng))
                reps.append(gmp(z(normalise(m)), 100, rng)[0])
            r = {c: float(np.mean([q[c] for q in reps])) for c in reps[0]}
            r["p"] = float(np.median([q["p"] for q in reps]))
            r["gmp_cor_sd"], r["thin_depth"] = float(np.std([q["gmp_cor"] for q in reps], ddof=1)), depth
            return dict(kind=kind, dataset=name, variant=variant, **r), None
        m = normalise(cnt.astype(float))
        if variant == "log":
            m = np.log1p(m * np.median(cnt.sum(1)))
        if variant == "rank":
            m = pd.DataFrame(m).rank().values
        if variant == "within_set":
            for s in np.unique(sets):
                m[sets == s] = z(m[sets == s])
            r, w, v, mx = gmp(m, n_perm, rng, sets)
        else:
            r, w, v, mx = gmp(z(m), n_perm, rng)
        r["nonzero_fraction"] = float((cnt > 0).mean())
        r["median_reads_panel"] = float(np.median(cnt.sum(1)))
        extra = None
        if variant == "primary":
            # What does the leading mode follow? (depth, detection, library set) and which genes load on it?
            zz, top = z(m), v[:, -1]
            sub = G["meta"].loc[x.index]
            cc = lambda a: float(pd.Series(top).corr(pd.Series(np.asarray(a, float)), method="spearman"))
            tot = ((top - top.mean()) ** 2).sum()
            eta = sum((sets == s).sum() * (top[sets == s].mean() - top.mean()) ** 2 for s in np.unique(sets)) / tot
            load = zz.T @ top
            o = np.argsort(-np.abs(load))[:25]
            diag = dict(rho_log_reads=abs(cc(np.log(sub["coding_reads"]))), rho_genes=abs(cc(sub["coding_genes_gt5"])),
                        eta2_library_set=float(eta), top_genes=[(x.columns[i], round(float(load[i] / np.linalg.norm(load)), 3)) for i in o])
            r.update({a: b for a, b in diag.items() if a != "top_genes"})
            scr = np.mean([spectrum(scramble(zz, rng)) for _ in range(20)], axis=0)
            extra = dict(eig=w, eig_scr=scr, perm_max=mx, top_genes=diag["top_genes"])
        return dict(kind=kind, dataset=name, variant=variant, **r), extra
    if kind == "mix":                                     # positive control: phases mixed at the size of one phase
        x, _ = matq_matrix(G["k"], G["meta"], "all", "primary")
        ph = G["meta"].loc[x.index, "phase"].values
        i = np.concatenate([rng.choice(np.flatnonzero(ph == q), G["n_ref"] // 4, replace=False) for q in PHASES])
        cnt = G["k"].loc[x.index[i]]
        cnt = cnt.loc[:, (cnt > DETECT_READS).mean(0) >= MIN_FRAC].values.astype(float)
        r = gmp(z(normalise(cnt)), N_PERM_REF, rng)[0]
        return dict(kind=kind, dataset="Four phases mixed", variant=f"draw{seed}", **r), None
    x = G["ref"][name]                                    # reference
    cnt = x[rng.choice(x.shape[0], G["n_ref"], replace=False)]
    cnt = cnt[:, (cnt > 0).mean(0) >= MIN_FRAC]
    cnt = cnt[cnt.sum(1) > 0]
    r = gmp(z(normalise(cnt)), N_PERM_REF, rng)[0]
    r["median_reads_panel"], r["nonzero_fraction"] = float(np.median(cnt.sum(1))), float((cnt > 0).mean())
    return dict(kind="reference", dataset=name, variant=f"draw{seed}", **r), None


G = {}


def init(g):
    G.update(g)


def check_against_repo(k, meta):
    """The Gram-matrix shortcut must agree with get_eig_dist (10 scrambles, unseeded)."""
    import src.analysis_functions as af
    x, _ = matq_matrix(k, meta, "MEP", "primary")
    m = x.values.astype(float)
    with contextlib.redirect_stdout(io.StringIO()):
        e, e0, _ = af.get_eig_dist(m, norm=True, norm_method="sum", norm_sum=50)
    r, w, _, _ = gmp(z(normalise(m)), 100, np.random.default_rng(1))
    return dict(max_abs_eigenvalue_diff=float(np.abs(np.sort(e)[::-1][:len(w)] - w[::-1]).max()),
                threshold_get_eig_dist=float(e0.max()), threshold_here=r["threshold"],
                gmp_cor_get_eig_dist=float(np.clip(e - e0.max(), 0, None).sum()), gmp_cor_here=r["gmp_cor"])


def main():
    t0, ts = time.time(), datetime.now().strftime("%Y%m%d_%H%M%S")
    tag = f"matq_seq_gmp_cor_{ts}"
    k, meta, nc = load_matq()
    n_ref = int(meta.loc[~meta["outlier"]].groupby("phase").size().min())
    ref = {}
    for lab, f, _ in REFERENCES:
        d = pd.read_csv(os.path.join(REPO, f), index_col=0)
        if "Expira" in f:
            assert set(EXPIRA_DROP) <= set(d.columns)
            d = d.drop(columns=EXPIRA_DROP)
        ref[lab] = d.values.astype(float)
    g = dict(k=k, meta=meta, ref=ref, n_ref=n_ref)

    jobs = [("matq", ph, v, i) for i, (ph, v) in enumerate((p, v) for p in PHASES for v in VARIANTS)]
    jobs += [("mix", "mix", "", 1000 + i) for i in range(N_REF_DRAWS)]
    jobs += [("ref", lab, "", 2000 + i) for lab, _, _ in REFERENCES for i in range(N_REF_DRAWS)]
    jobs.sort(key=lambda j: j[2] not in ("thinned", "primary"))       # slow jobs first
    with Pool(WORKERS, initializer=init, initargs=(g,)) as pool:
        res = pool.map(run_job, jobs, chunksize=1)
    df = pd.DataFrame([r for r, _ in res])
    group = {lab: gr for lab, _, gr in REFERENCES}
    df["group"] = df["dataset"].map(group).fillna("MATQ-seq")
    check = check_against_repo(k, meta)

    for s in ("raw", "logs"):
        os.makedirs(os.path.join(OUT, s), exist_ok=True)
    p = lambda s, e: os.path.join(OUT, s, tag + e)
    df.to_csv(p("raw", ".csv"), index=False)
    meta.to_csv(p("raw", "_cells.csv"))
    npz, genes = {}, {}
    for r, ex in res:
        if ex:
            genes[r["dataset"]] = ex.pop("top_genes")
            npz.update({f"{r['dataset']}__{a}": b for a, b in ex.items()})
    np.savez_compressed(p("raw", "_eigenvalues.npz"), **npz)
    sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
    log = dict(timestamp=ts, script="scripts/matq_seq_gmp_cor.py", runtime_s=round(time.time() - t0, 1),
               source=dict(geo="GSE218632", paper="Homberger et al. 2023, mBio 14:e0355722, doi:10.1128/mbio.03557-22",
                           counts_sha256=sha(COUNTS), metadata_sha256=sha(META)),
               parameters=dict(detect_reads=DETECT_READS, min_cell_fraction=MIN_FRAC, outlier_rule="|z| > 2 on features > 5 reads, per phase",
                               outliers=meta.index[meta["outlier"]].tolist(), n_perm=dict(primary=N_PERM_MAIN, variants=N_PERM_VAR, thinned_and_references=N_PERM_REF),
                               reference_cells=n_ref, reference_draws=N_REF_DRAWS, thin_draws=N_THIN, thin_quantile=THIN_QUANTILE,
                               matched_panel=N_PANEL, seed=SEED, workers=WORKERS, noncoding_features_removed=len(nc), expira_dropped=EXPIRA_DROP),
               variants=VARIANTS, references=[dict(label=a, file=b, group=c) for a, b, c in REFERENCES],
               cells_per_phase=meta.loc[~meta["outlier"]].groupby("phase").size().to_dict(),
               check_against_get_eig_dist=check, leading_mode_genes=genes, results=json.loads(df.to_json(orient="records")))
    with open(p("logs", ".json"), "w") as fh:
        json.dump(log, fh, indent=1)

    L = [f"MATQ-seq GMP-Cor (GSE218632), run {ts}", f"check vs get_eig_dist: {json.dumps(check)}", ""]
    m = df[df.kind == "matq"]
    pr = m[m.variant == "primary"].set_index("dataset").loc[PHASES]
    L += ["PRIMARY", pr[["n_cells", "n_genes", "median_reads_panel", "nonzero_fraction", "gmp_cor", "gmp_cor_wide", "gmp_cor_per_1000_genes", "n_modes",
                          "lambda_max", "threshold", "p", "top_mode_cells", "rho_log_reads", "rho_genes", "eta2_library_set"]].round(4).T.to_string(), ""]
    for c in ("gmp_cor", "gmp_cor_wide", "p", "n_genes", "top_mode_cells"):
        L += [f"VARIANTS: {c}", m.pivot(index="variant", columns="dataset", values=c).loc[list(VARIANTS), PHASES].round(3).to_string(), ""]
    q = df[df.kind != "matq"].groupby(["group", "dataset"])
    L += [f"REFERENCES and mixed phases, {n_ref} cells, {N_REF_DRAWS} draws",
          q.agg(n_genes=("n_genes", "median"), umi=("median_reads_panel", "median"), gmp=("gmp_cor", "median"), lo=("gmp_cor", "min"), hi=("gmp_cor", "max"),
                wide=("gmp_cor_wide", "median"), per_1000=("gmp_cor_per_1000_genes", "median"), sig=("p", lambda s: (s < .05).mean()),
                top_cells=("top_mode_cells", "median")).round(2).to_string(), ""]
    L += [f"leading-mode genes {a}: " + ", ".join(f"{g_}({l:+.2f})" for g_, l in genes[a]) for a in PHASES]
    with open(p("raw", ".txt"), "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L), f"\nruntime {time.time() - t0:.0f}s\n{tag}")


if __name__ == "__main__":
    main()
