"""Import PETRI-seq Experiment 2.01 (Blattman et al. 2020, GEO GSE141018 / GSM4489500).

Reviewer #5, comment 2.4a: an external dataset from a non-droplet (split-pool) platform.

The GEO matrix is a dense tab-separated barcode x operon table (~1.3 GB uncompressed),
holding every barcode (threshold_0) and both species, with sense and anti-sense features.
rRNA is not in the matrix. This script:
  1. streams it into a sparse CSR matrix (saved as .npz with barcode/feature tables),
  2. assigns species per barcode and growth phase from the round-1 (RT) barcode,
  3. writes a per-barcode summary table.

Phase key (GEO sample description): exponential wild-type E. coli in RT-plate columns 1-6,
stationary wild-type E. coli in columns 7-12 (barcodes 7-12, 19-24, 31-36, ...).
bc1 index n (1..96) -> column ((n - 1) % 12) + 1.

Run from scripts/:  python petri_seq_import.py
"""
import gzip
import os
import re

import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW_DIR = os.path.join(REPO, "data", "external", "PETRI_seq_GSE141018")
RAW = os.path.join(
    RAW_DIR,
    "GSM4489500_SB442_17bp_R2_trimmed_v4_v11_threshold_0_merged_mixed_species_gene_matrix.txt.gz",
)
OUT_DIR = os.path.join(RAW_DIR, "processed")
PREFIX = "petri_2.01"
CHUNK = 2000


def read_sparse(path):
    with gzip.open(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
    features = header[1:]
    blocks, barcodes = [], []
    dtypes = {header[0]: str, **{f: np.float32 for f in features}}
    reader = pd.read_csv(path, sep="\t", index_col=0, chunksize=CHUNK, dtype=dtypes)
    for i, chunk in enumerate(reader):
        barcodes.extend(chunk.index.tolist())
        vals = chunk.values
        if not np.allclose(vals, np.round(vals)):
            raise ValueError("non-integer counts in chunk %d" % i)
        blocks.append(sp.csr_matrix(vals.astype(np.int32)))
        print("  rows read: %d" % len(barcodes), flush=True)
    return sp.vstack(blocks).tocsr(), barcodes, features


def feature_table(features):
    rows = []
    for f in features:
        genome, name = f.split(":", 1)
        antisense = name.startswith("anti-")
        if genome == "U00096":
            species, replicon = "E. coli", "chromosome"
        elif genome == "CP000255":
            species, replicon = "S. aureus", "chromosome"
        else:
            species, replicon = "S. aureus", "plasmid"
        rows.append(dict(feature=f, genome=genome, name=name[5:] if antisense else name,
                         antisense=antisense, species=species, replicon=replicon))
    return pd.DataFrame(rows)


def barcode_table(barcodes, X, feats):
    pat = re.compile(r"_bc1_(\d+)_bc2_(\d+)_bc3_(\d+)$")
    bc = np.array([list(map(int, pat.search(b).groups())) for b in barcodes])
    ec_s = (feats.species.eq("E. coli") & ~feats.antisense).values
    ec_a = (feats.species.eq("E. coli") & feats.antisense).values
    sa_s = (feats.species.eq("S. aureus") & ~feats.antisense).values
    sa_a = (feats.species.eq("S. aureus") & feats.antisense).values
    df = pd.DataFrame(dict(
        barcode=barcodes, bc1=bc[:, 0], bc2=bc[:, 1], bc3=bc[:, 2],
        ecoli_sense=np.asarray(X[:, ec_s].sum(1)).ravel(),
        ecoli_anti=np.asarray(X[:, ec_a].sum(1)).ravel(),
        saureus_sense=np.asarray(X[:, sa_s].sum(1)).ravel(),
        saureus_anti=np.asarray(X[:, sa_a].sum(1)).ravel(),
        ecoli_operons=np.asarray((X[:, ec_s] > 0).sum(1)).ravel(),
    ))
    df["rt_column"] = (df.bc1 - 1) % 12 + 1
    df["phase"] = np.where(df.rt_column <= 6, "exponential", "stationary")
    df["ecoli_total"] = df.ecoli_sense + df.ecoli_anti
    df["saureus_total"] = df.saureus_sense + df.saureus_anti
    tot = df.ecoli_total + df.saureus_total
    df["ecoli_frac"] = np.where(tot > 0, df.ecoli_total / tot.clip(lower=1), np.nan)
    return df


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    print("reading", RAW)
    X, barcodes, features = read_sparse(RAW)
    feats = feature_table(features)
    bcs = barcode_table(barcodes, X, feats)
    sp.save_npz(os.path.join(OUT_DIR, PREFIX + "_counts.npz"), X)
    feats.to_csv(os.path.join(OUT_DIR, PREFIX + "_features.csv"), index=False)
    bcs.to_csv(os.path.join(OUT_DIR, PREFIX + "_barcodes.csv"), index=False)
    print("matrix", X.shape, "nnz", X.nnz, "total UMIs", int(X.sum()))


if __name__ == "__main__":
    main()
