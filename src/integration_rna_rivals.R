# CNVassoc 2.2 (authors' R code, sourced from the CRAN archive) on the worlds written by integration_rna_rivals.py
a <- commandArgs(TRUE); tools <- a[1]; tmp <- a[2]; ks <- as.integer(a[-(1:2)])
.libPaths(c(file.path(tools, "rlib"), .libPaths()))
suppressMessages({library(survival); library(mixdist); library(mclust)})
for (f in list.files(file.path(tools, "CNVassoc/R"), full.names = TRUE)) if (!grepl("firstlib", f)) source(f, encoding = "latin1")
one <- function(d) {
  tg <- d$c == 1; v <- d$v[tg]
  pr <- NULL
  for (m in c("mixdist", "mclust", "EMmixt")) {   # package default first, its other options only if it fails
    pr <- tryCatch({g <- cnv(v, num.class = 2, mix.method = m, check.cnv = FALSE); p <- attr(g, "probabilities")
      if (ncol(p) != 2 || any(!is.finite(p))) NULL else if (diff(as.numeric(attr(g, "means"))) < 0) p[, 2:1] else p}, error = function(e) NULL)
    if (!is.null(pr)) break
  }
  if (is.null(pr)) return(NA)
  P <- matrix(0, nrow(d), 2); P[!tg, ] <- cbind(d$x[!tg], 1 - d$x[!tg]); P[tg, ] <- pr   # source patients: true label known
  d$g <- cnv(P / rowSums(P), check.cnv = FALSE)
  for (em in c(0, 20)) {
    b <- tryCatch({f <- CNVassoc(Surv(t, e) ~ g + z1 + z2 + z3 + z4 + c, data = d, family = "weibull", emsteps = em, max.iter = 60); f$coefficients[1, 1] - f$coefficients[1, 2]},
                  error = function(e) NA)
    if (is.finite(b) && abs(b) < 10) return(b)
  }
  NA
}
for (k in ks) {
  d <- read.csv(sprintf("%s/cell_%02d.csv", tmp, k))
  est <- sapply(split(d, d$w), function(q) suppressWarnings(one(q)))
  write.csv(data.frame(w = names(est), est = as.numeric(est)), sprintf("%s/cnv_%02d.csv", tmp, k), row.names = FALSE)
}
