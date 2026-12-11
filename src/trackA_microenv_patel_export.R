# Patel/Tessema 2024 non-tumor-cell Seurat object export.
# mode "labels": write metadata only (allowed before prereg lock). mode "counts": write raw RNA counts (locked test only).
suppressMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
f <- args[1]; out <- args[2]; mode <- args[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
x <- readRDS(f)
md <- x@meta.data
if (mode == "labels") {
  md$cell <- rownames(md)
  write.csv(md, file.path(out, "nontumor_labels.csv"), row.names = FALSE)
  cat("labels", nrow(md), "\n"); print(colnames(md))
} else {
  keep_p <- c("Gr4-GBM-1", "Gr4-GBM-2", "Gr4-GBM-3", "Gr4-AST", "Gr3-ODG")
  k <- md$patient %in% keep_p
  cnt <- tryCatch(x@assays$RNA@counts, error = function(e) x@assays$RNA@layers$counts)
  cnt <- cnt[, k]
  writeMM(as(cnt, "CsparseMatrix"), file.path(out, "nt_counts.mtx"))
  writeLines(rownames(cnt), file.path(out, "nt_genes.txt"))
  writeLines(colnames(cnt), file.path(out, "nt_cells.txt"))
  cat("exported", ncol(cnt), "cells\n")
}
