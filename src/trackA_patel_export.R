# Export raw RNA counts + labels from the Patel/Tessema 2024 tumor-cell Seurat object.
# Keeps only patients with both CE and NE cells. No scoring is done here.
suppressMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
f <- args[1]; out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
x <- readRDS(f)
md <- x@meta.data
cnt <- tryCatch(x@assays$RNA@counts, error = function(e) x@assays$RNA@layers$counts)
keep_p <- c("Gr4-GBM-1", "Gr4-GBM-2", "Gr4-GBM-3", "Gr4-AST", "Gr3-ODG")
k <- md$patient %in% keep_p
cnt <- cnt[, k]; md <- md[k, ]
writeMM(as(cnt, "CsparseMatrix"), file.path(out, "counts.mtx"))
writeLines(rownames(cnt), file.path(out, "genes.txt"))
write.csv(data.frame(cell = colnames(cnt), patient = md$patient, region = md$region),
          file.path(out, "cells.csv"), row.names = FALSE)
cat("exported", ncol(cnt), "cells x", nrow(cnt), "genes\n")
