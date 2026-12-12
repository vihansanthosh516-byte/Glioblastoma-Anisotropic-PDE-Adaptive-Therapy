args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
suppressPackageStartupMessages(library(minfi))
specimens <- read.delim(args[[1]], check.names = FALSE)
reference_ids <- readLines(args[[2]])
for (i in seq_len(nrow(specimens))) {
    path <- specimens$basename[[i]]
    red <- paste0(path, "_Red.idat.gz")
    green <- paste0(path, "_Grn.idat.gz")
    stopifnot(file.exists(red), file.exists(green))
    array <- read.metharray(path, extended = FALSE, verbose = FALSE)
    pval <- detectionP(array)[, 1]
    methylation <- preprocessIllumina(
        array, bg.correct = TRUE, normalize = "controls", reference = 1
    )
    betas <- getBeta(methylation)[, 1]
    usable <- !is.na(pval[names(betas)]) & pval[names(betas)] <= 0.01
    betas <- betas[usable]
    prefixes <- sub("_[A-Za-z0-9]+$", "", names(betas))
    selected <- prefixes %in% reference_ids
    values <- betas[selected]
    names(values) <- prefixes[selected]
    summed <- rowsum(matrix(values, ncol = 1), names(values), reorder = FALSE)
    counts <- table(names(values))
    averaged <- setNames(summed[, 1] / as.numeric(counts[rownames(summed)]), rownames(summed))
    outfile <- file.path(args[[3]], paste0(specimens$sample[[i]], ".bin"))
    temporary <- paste0(outfile, ".partial")
    connection <- file(temporary, open = "wb")
    writeBin(as.double(averaged[reference_ids]), connection, size = 4, endian = "little")
    close(connection)
    stopifnot(file.rename(temporary, outfile))
}