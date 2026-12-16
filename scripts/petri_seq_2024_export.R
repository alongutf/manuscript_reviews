# Export selected populations from Blattman et al. 2024 (Nature; GEO GSE229435) for the
# GMP-Cor applicability test (Reviewer #5, comment 2.4a).
#
# Input: GSE229435_seurat_full_with_CFT.rds (raw, NOT downsampled counts; all barcodes;
#        5,395 genes + one lumped 'rRNA' feature; population label in meta$cell.type).
#        Already on disk in the rnaseq_correlations project (no download needed).
# Output (per population, in data/external/PETRI_seq_GSE229435/processed/):
#        <pop>_counts.mtx   genes x barcodes, integer UMIs, rRNA row INCLUDED
#        <pop>_genes.csv    feature names (row order of the .mtx)
#        <pop>_barcodes.csv barcode names (column order of the .mtx)
#
# Run from scripts/:  Rscript petri_seq_2024_export.R [POP1 POP2 ...]
suppressMessages({library(Seurat); library(Matrix)})

RDS  <- "C:/Users/owner/Documents/Projects/rnaseq_correlations/data/tavazoee_2024/GSE229435_seurat_full_with_CFT.rds"
OUT  <- file.path("..", "data", "external", "PETRI_seq_GSE229435", "processed")
POPS <- commandArgs(trailingOnly = TRUE)  # optional: population names; default below
if (length(POPS) == 0) POPS <- c("WT_1hr_20220331", "WT_1hr_20220527")

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
so  <- readRDS(RDS)
cnt <- GetAssayData(so, layer = "counts")
ct  <- as.character(so$cell.type)
for (p in POPS) {
  m <- cnt[, ct == p, drop = FALSE]
  writeMM(m, file.path(OUT, paste0(p, "_counts.mtx")))
  write.csv(data.frame(gene = rownames(m)), file.path(OUT, paste0(p, "_genes.csv")), row.names = FALSE)
  write.csv(data.frame(barcode = colnames(m)), file.path(OUT, paste0(p, "_barcodes.csv")), row.names = FALSE)
  cat(p, ":", ncol(m), "barcodes x", nrow(m), "features\n")
}
