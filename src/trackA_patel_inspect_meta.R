# Label-only inspection of Patel/Tessema 2024 tumor-cell object (no expression looked at).
args <- commandArgs(trailingOnly = TRUE)
f <- args[1]
x <- readRDS(f)
cat("class:", class(x), "\n")
md <- tryCatch(x@meta.data, error = function(e) NULL)
if (is.null(md)) { cat("slots:", slotNames(x), "\n"); quit(status = 1) }
cat("ncells:", nrow(md), "\n")
cat("columns:", paste(colnames(md), collapse = ", "), "\n")
for (cn in colnames(md)) {
  v <- md[[cn]]
  if (is.character(v) || is.factor(v)) {
    u <- unique(as.character(v))
    if (length(u) <= 40) { cat("\n==", cn, "==\n"); print(table(v)) }
  }
}
cat("\nassays:", paste(names(x@assays), collapse = ", "), "\n")
cat("\n== patient x region ==\n"); print(table(md$patient, md$region))
cat("\nRNA counts layer present:", !is.null(tryCatch(x@assays$RNA@counts, error=function(e) tryCatch(x@assays$RNA@layers$counts, error=function(e) NULL))), "\n")
