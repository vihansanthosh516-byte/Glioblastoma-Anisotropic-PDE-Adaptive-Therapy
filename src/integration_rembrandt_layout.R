# chip layout (Bioconductor hgu133plus2cdf) to a plain table: probe set name, cell indices of its perfect-match spots
a <- commandArgs(TRUE); e <- new.env(); load(a[1], envir = e); cdf <- get(ls(e)[1], envir = e); n <- ls(cdf)
writeLines(paste(n, vapply(n, function(k) paste(cdf[[k]][, 1], collapse = " "), ""), sep = "\t"), a[2])
cat(length(n), "probe sets\n")
