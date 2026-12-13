# Refit the published CNAPE elastic-net logistic procedure and genome-wide comparator.
args <- commandArgs(trailingOnly=TRUE)
.libPaths(c(normalizePath(args[1],winslash="/"),.libPaths()))
suppressPackageStartupMessages(library(glmnet))
jobs <- jsonlite::fromJSON(args[2], simplifyVector=FALSE)
penalty <- c(1,.3,.1,.03,.01,.003,.001,.0003,.0001)
for (job in jobs) {
    a <- readBin(job$x,"double",n=job$rows*job$cols,size=8,endian="little")
    x <- matrix(a,nrow=job$rows,ncol=job$cols,byrow=TRUE)
    y <- unlist(job$y)
    tr <- seq_along(y)
    stopifnot(all(is.finite(x)),length(unique(y))==2,nrow(x)>length(y))
    g <- glmnet(x[tr,,drop=FALSE],y,family="binomial",alpha=job$alpha,standardize=TRUE,
                lambda=penalty,control=list(thresh=1e-9,maxit=1000000))
    stopifnot(g$jerr==0, length(g$lambda)==length(penalty))
    pred <- predict(g,newx=x[-tr,,drop=FALSE],type="response")
    stopifnot(all(is.finite(pred)))
    writeBin(as.double(t(pred)),job$pred,size=8,endian="little")
    writeBin(as.double(as.matrix(coef(g))),paste0(job$pred,".coef"),size=8,endian="little")
}
