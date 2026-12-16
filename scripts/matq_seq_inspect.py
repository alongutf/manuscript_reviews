"""Inspect the MATQ-seq Salmonella table (Imdahl et al. 2020, Nat. Microbiol.; GEO GSE119888).

Reviewer #5, comment 2.4a: is this plate-based dataset usable for a GMP-Cor test?
No GMP-Cor is computed here. The script only describes the data: cell numbers, read depth,
RNA classes and gene detection.

Inputs (data/external/MATQ_seq_GSE119888/raw/, gitignored):
  GSE119888_salmonella_table.csv.gz           genes x libraries, featureCounts read counts (no UMIs)
  GSE119888-GPL28338_series_matrix.txt.gz     per-library condition and number of sorted cells
  Salmonella_SL1344.ASM21085v2.40.gtf.gz      Ensembl Bacteria release 40 annotation; the only
                                               release whose EBG* IDs match the table (475/475)

Outputs (results/matq_seq/):
  raw/matq_seq_salmonella_libraries_<ts>.csv  per-library statistics
  raw/matq_seq_salmonella_summary_<ts>.txt    human-readable summary
  logs/matq_seq_salmonella_inspect_<ts>.json  parameters and all summary numbers

Run from scripts/:  python matq_seq_inspect.py
"""
import gzip
import json
import os
import re
from datetime import datetime

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW_DIR = os.path.join(REPO, "data", "external", "MATQ_seq_GSE119888", "raw")
TABLE = os.path.join(RAW_DIR, "GSE119888_salmonella_table.csv.gz")
SERIES = os.path.join(RAW_DIR, "GSE119888-GPL28338_series_matrix.txt.gz")
GTF = os.path.join(RAW_DIR, "Salmonella_SL1344.ASM21085v2.40.gtf.gz")
OUT = os.path.join(REPO, "results", "matq_seq")

# Libraries the authors excluded as PCA outliers (GEO overall design / paper Methods).
OUTLIERS = ["M2G3", "M3C4", "M2H7", "M2B7", "M2C10"]
DETECT_READS = 5  # paper: a gene is detected with > 5 reads
CONDITIONS = ["Late Stationary Phase", "NaCl Shock", "Anaerobic Shock"]


def read_series_matrix(path):
    rows = {}
    with gzip.open(path, "rt", encoding="utf8") as fh:
        for line in fh:
            if not line.startswith("!Sample_"):
                continue
            key, *vals = line.rstrip("\n").split("\t")
            vals = [v.strip('"') for v in vals]
            if key == "!Sample_characteristics_ch1":
                tag = vals[0].split(":")[0]
                rows[tag] = [v.split(": ", 1)[1] for v in vals]
            else:
                rows[key[len("!Sample_"):]] = vals
    meta = pd.DataFrame(
        {
            "library": rows["title"],
            "gsm": rows["geo_accession"],
            "condition": rows["condition"],
            "n_cells": [int(x) for x in rows["number of cells"]],
        }
    ).set_index("library")
    return meta


def read_gtf_genes(path):
    recs = []
    with gzip.open(path, "rt", encoding="utf8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] != "gene":
                continue
            attr = dict(re.findall(r'(\S+) "([^"]*)"', f[8]))
            recs.append(
                {
                    "gene_id": attr["gene_id"],
                    "gene_name": attr.get("gene_name", ""),
                    "biotype": attr.get("gene_biotype", ""),
                    "seqname": f[0],
                }
            )
    return pd.DataFrame(recs).drop_duplicates("gene_id").set_index("gene_id")


def rna_class(row):
    bt = row["biotype"]
    if bt == "rRNA":
        return "rRNA"
    if bt == "tRNA":
        return "tRNA"
    if bt == "protein_coding":
        return "mRNA_plasmid" if row["plasmid"] else "mRNA"
    return "other_ncRNA"


def q(x):
    x = np.asarray(x, dtype=float)
    return {
        "n": int(x.size),
        "mean": float(x.mean()),
        "sd": float(x.std(ddof=1)) if x.size > 1 else float("nan"),
        "median": float(np.median(x)),
        "min": float(x.min()),
        "max": float(x.max()),
    }


def main():
    ts = datetime.now().strftime("%Y%m%d_%H%M%S")
    for sub in ("raw", "logs"):
        os.makedirs(os.path.join(OUT, sub), exist_ok=True)

    counts = pd.read_csv(TABLE, index_col=0)
    meta = read_series_matrix(SERIES)
    genes = read_gtf_genes(GTF)

    missing_meta = sorted(set(counts.columns) - set(meta.index))
    missing_annot = sorted(set(counts.index) - set(genes.index))
    meta = meta.loc[counts.columns]
    ann = genes.reindex(counts.index)
    ann["biotype"] = ann["biotype"].fillna("unannotated")
    chrom = ann["seqname"].value_counts().idxmax()
    ann["plasmid"] = ann["seqname"].notna() & (ann["seqname"] != chrom)
    ann["rna_class"] = ann.apply(rna_class, axis=1)

    # ---- per-library statistics ------------------------------------------------------
    cls_sum = counts.groupby(ann["rna_class"]).sum().T
    for c in ["rRNA", "tRNA", "mRNA", "mRNA_plasmid", "other_ncRNA"]:
        if c not in cls_sum:
            cls_sum[c] = 0
    lib = meta.copy()
    lib["outlier"] = lib.index.isin(OUTLIERS)
    lib["total_reads"] = counts.sum(axis=0)
    for c in ["rRNA", "tRNA", "mRNA", "mRNA_plasmid", "other_ncRNA"]:
        lib[f"{c}_reads"] = cls_sum[c]
    lib["rRNA_tRNA_frac"] = (lib["rRNA_reads"] + lib["tRNA_reads"]) / lib["total_reads"]
    non_rt = ann["rna_class"].isin(["mRNA", "mRNA_plasmid", "other_ncRNA"])
    pc = ann["rna_class"].isin(["mRNA", "mRNA_plasmid"])
    lib["non_rRNA_tRNA_reads"] = counts[non_rt].sum(axis=0)
    lib["genes_detected_gt5_non_rRNA_tRNA"] = (counts[non_rt] > DETECT_READS).sum(axis=0)
    lib["pc_genes_detected_gt0"] = (counts[pc] > 0).sum(axis=0)
    lib["pc_genes_detected_gt5"] = (counts[pc] > DETECT_READS).sum(axis=0)
    mr = counts[pc]
    lib["top1_gene_share_of_mRNA"] = mr.max(axis=0) / mr.sum(axis=0)
    lib["top1_gene"] = mr.idxmax(axis=0)
    top10 = mr.apply(lambda s: s.nlargest(10).sum())
    lib["top10_gene_share_of_mRNA"] = top10 / mr.sum(axis=0)
    lib_path = os.path.join(OUT, "raw", f"matq_seq_salmonella_libraries_{ts}.csv")
    lib.to_csv(lib_path)

    # ---- group summaries -------------------------------------------------------------
    stat_cols = [
        "total_reads", "non_rRNA_tRNA_reads", "mRNA_reads", "rRNA_tRNA_frac",
        "genes_detected_gt5_non_rRNA_tRNA", "pc_genes_detected_gt0", "pc_genes_detected_gt5",
        "top1_gene_share_of_mRNA", "top10_gene_share_of_mRNA",
    ]
    groups = {}
    kept = lib[~lib["outlier"]]
    for ncell in (1, 10):
        for cond in CONDITIONS + ["all"]:
            sel = kept[kept["n_cells"] == ncell]
            if cond != "all":
                sel = sel[sel["condition"] == cond]
            groups[f"{ncell}cell|{cond}"] = {c: q(sel[c]) for c in stat_cols}

    # ---- gene-level statistics, single cells only (outliers removed) -----------------
    gene_stats = {}
    sc_lib = kept[kept["n_cells"] == 1]
    for cond in CONDITIONS + ["all"]:
        cols = sc_lib.index if cond == "all" else sc_lib.index[sc_lib["condition"] == cond]
        m = counts.loc[pc, cols]
        n = m.shape[1]
        det0 = (m > 0).sum(axis=1)
        det5 = (m > DETECT_READS).sum(axis=1)
        detected = m[det0 > 0]
        gene_stats[cond] = {
            "n_cells": int(n),
            "pc_genes_in_annotation": int(pc.sum()),
            "pc_genes_detected_in_>=1_cell": int((det0 >= 1).sum()),
            "pc_genes_detected_in_>=2_cells": int((det0 >= 2).sum()),
            "pc_genes_detected_in_>=10pct_cells": int((det0 >= 0.1 * n).sum()),
            "pc_genes_detected_in_>=50pct_cells": int((det0 >= 0.5 * n).sum()),
            "pc_genes_detected_in_all_cells": int((det0 == n).sum()),
            "pc_genes_gt5_reads_in_>=50pct_cells": int((det5 >= 0.5 * n).sum()),
            "pc_genes_seen_in_exactly_1_cell": int((det0 == 1).sum()),
            "nonzero_fraction_over_detected_genes": float((detected > 0).values.mean()),
            "nonzero_fraction_over_all_pc_genes": float((m > 0).values.mean()),
            "max_rank_of_gene_gene_correlation_matrix": int(n - 1),
        }

    # ---- reported vs reproduced ------------------------------------------------------
    sc_all = groups["1cell|all"]
    pool_all = groups["10cell|all"]
    counts_by = (
        kept.groupby(["n_cells", "condition"]).size().unstack(0).reindex(CONDITIONS)
    )
    all_by = lib.groupby(["n_cells", "condition"]).size().unstack(0).reindex(CONDITIONS)

    log = {
        "timestamp": ts,
        "script": "scripts/matq_seq_inspect.py",
        "source": {
            "paper": "Imdahl et al. 2020, Nat Microbiol 5:1202 (doi:10.1038/s41564-020-0774-1)",
            "geo": "GSE119888",
            "table": os.path.basename(TABLE),
            "series_matrix": os.path.basename(SERIES),
            "annotation": os.path.basename(GTF),
        },
        "parameters": {
            "outliers_removed": OUTLIERS,
            "detection_threshold_reads": DETECT_READS,
            "chromosome_seqname": chrom,
            "mRNA_definition": "Ensembl biotype protein_coding (chromosome; plasmid reported separately)",
        },
        "table_shape": {"genes": int(counts.shape[0]), "libraries": int(counts.shape[1])},
        "libraries_without_metadata": missing_meta,
        "genes_without_annotation": len(missing_annot),
        "biotype_counts": ann["biotype"].value_counts().to_dict(),
        "rna_class_counts": ann["rna_class"].value_counts().to_dict(),
        "libraries_all": {str(k): v for k, v in all_by.fillna(0).astype(int).to_dict().items()},
        "libraries_after_outlier_removal": {
            str(k): v for k, v in counts_by.fillna(0).astype(int).to_dict().items()
        },
        "outlier_identity": lib.loc[lib["outlier"], ["condition", "n_cells"]].to_dict("index"),
        "group_stats": groups,
        "single_cell_gene_stats": gene_stats,
        "outputs": {"libraries_csv": os.path.relpath(lib_path, REPO)},
    }
    log_path = os.path.join(OUT, "logs", f"matq_seq_salmonella_inspect_{ts}.json")
    with open(log_path, "w") as fh:
        json.dump(log, fh, indent=2, default=float)

    # ---- text summary ----------------------------------------------------------------
    def fmt(d, k, p=0):
        s = d[k]
        return f"{s['mean']:.{p}f} +/- {s['sd']:.{p}f} (median {s['median']:.{p}f}, {s['min']:.{p}f}-{s['max']:.{p}f})"

    L = []
    L.append("MATQ-seq Salmonella (GSE119888) - data inspection")
    L.append(f"run {ts}; table {counts.shape[0]} genes x {counts.shape[1]} libraries; reads, no UMIs")
    L.append(f"annotation: {len(missing_annot)} table genes unmatched; biotypes {ann['biotype'].value_counts().to_dict()}")
    L.append("")
    L.append("Libraries per condition (all / after removing 5 PCA outliers):")
    for cond in CONDITIONS:
        L.append(
            f"  {cond:22s} single {int(all_by.loc[cond].get(1, 0)):3d} / {int(counts_by.loc[cond].get(1, 0)):3d}"
            f"   10-pooled {int(all_by.loc[cond].get(10, 0)):3d} / {int(counts_by.loc[cond].get(10, 0)):3d}"
        )
    L.append(f"  outliers: {log['outlier_identity']}")
    L.append("")
    for key, title in [("1cell", "Single cells"), ("10cell", "10-cell pools")]:
        L.append(f"{title} (outliers removed): mean +/- sd (median, range)")
        for cond in CONDITIONS + ["all"]:
            g = groups[f"{key}|{cond}"]
            L.append(f"  [{cond}] n = {g['total_reads']['n']}")
            L.append(f"    total reads             {fmt(g, 'total_reads')}")
            L.append(f"    rRNA+tRNA fraction      {fmt(g, 'rRNA_tRNA_frac', 3)}")
            L.append(f"    non-rRNA/tRNA reads     {fmt(g, 'non_rRNA_tRNA_reads')}")
            L.append(f"    mRNA reads (chrom.)     {fmt(g, 'mRNA_reads')}")
            L.append(f"    genes >5 reads (paper)  {fmt(g, 'genes_detected_gt5_non_rRNA_tRNA')}")
            L.append(f"    CDS genes >0 reads      {fmt(g, 'pc_genes_detected_gt0')}")
            L.append(f"    top-1 gene mRNA share   {fmt(g, 'top1_gene_share_of_mRNA', 3)}")
            L.append(f"    top-10 gene mRNA share  {fmt(g, 'top10_gene_share_of_mRNA', 3)}")
        L.append("")
    L.append("Paper: genes >5 reads 170 +/- 81 (single), 413 +/- 237 (10-pooled); rRNA+tRNA ~93%.")
    L.append(
        f"Here:  {sc_all['genes_detected_gt5_non_rRNA_tRNA']['mean']:.0f} +/- {sc_all['genes_detected_gt5_non_rRNA_tRNA']['sd']:.0f} (single), "
        f"{pool_all['genes_detected_gt5_non_rRNA_tRNA']['mean']:.0f} +/- {pool_all['genes_detected_gt5_non_rRNA_tRNA']['sd']:.0f} (10-pooled); "
        f"rRNA+tRNA {lib['rRNA_tRNA_frac'].mean():.3f} (all libraries)."
    )
    L.append("")
    L.append("Gene detection across single cells (protein-coding genes, outliers removed):")
    for cond, s in gene_stats.items():
        L.append(f"  [{cond}] n_cells = {s['n_cells']}")
        for k, v in s.items():
            if k != "n_cells":
                L.append(f"    {k:42s} {v:.3f}" if isinstance(v, float) else f"    {k:42s} {v}")
    txt_path = os.path.join(OUT, "raw", f"matq_seq_salmonella_summary_{ts}.txt")
    with open(txt_path, "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))
    print(f"\nwrote {os.path.relpath(lib_path, REPO)}\n      {os.path.relpath(txt_path, REPO)}\n      {os.path.relpath(log_path, REPO)}")


if __name__ == "__main__":
    main()
