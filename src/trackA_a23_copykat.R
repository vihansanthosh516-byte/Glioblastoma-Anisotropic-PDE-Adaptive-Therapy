# A23 inductive bulk adapter. One TPM column per tissue specimen.
# Only discovery training columns can influence probes, reference and breakpoints.
args <- commandArgs(trailingOnly=TRUE)
cache <- normalizePath(args[1],winslash="/")
.libPaths(c(cache,.libPaths()))
pkg <- file.path(cache,"copykat-01924c0999bb660064da8d3e1561615ac6efb76f")
load(file.path(pkg,"data","sysdata.rda"))
# Windows cli crashes at process shutdown on this machine. Load only the
# published mixture functions and registered kernel, without the plotly stack.
parts <- file.path("mixtools","R",c("normalmixinit.R","parse.constraints.R","normalmixEM.R"))
untar(file.path(cache,"mixtools-src.tar.gz"),files=parts,exdir=tempdir(),tar="internal")
for (s in parts) source(file.path(tempdir(),s))
dll <- dyn.load(file.path(cache,"mixtools","libs","x64","mixtools.dll"))
C_normpost <- getDLLRegisteredRoutines(dll)$.C[["normpost"]]
for (s in c("baseline.norm.cl.R","baseline.GMM.R","CNA.MCMC.R")) {
    code <- readLines(file.path(pkg,"R",s),warn=FALSE)
    eval(parse(text=gsub("mixtools::normalmixEM","normalmixEM",code,fixed=TRUE)))
}
suppressPackageStartupMessages(library(matrixStats))
set.seed(20261211)

smooth_tpm <- function(x) {
    model <- dlm::dlmModPoly(order=1, dV=.16, dW=.001)
    f <- function(v) {
        z <- log(sqrt(v)+sqrt(v+1))
        s <- as.numeric(dlm::dlmSmooth(z-mean(z),model)$s)[-1]
        s-mean(s)
    }
    y <- vapply(seq_len(ncol(x)),function(i) f(x[,i]),numeric(nrow(x)))
    dimnames(y) <- dimnames(x)
    y
}

fit_copy <- function(x) {
    # Equivalent to symbol annotation in annotateGenes.hg20, using unique HGNC symbols.
    stopifnot(!anyDuplicated(rownames(x)),all(is.finite(x)),min(x)>=0,min(colSums(x>0))>=200)
    a <- full.anno[!duplicated(full.anno$hgnc_symbol),]
    expressed <- rownames(x)[rowMeans(x>0)>.05]
    a <- a[a$hgnc_symbol %in% expressed & !grepl("^HLA-",a$hgnc_symbol) &
               !(a$hgnc_symbol %in% cyclegenes[[1]]),]
    a <- a[order(as.numeric(a$abspos)),]
    raw <- x[a$hgnc_symbol,,drop=FALSE]
    keep <- rowMeans(raw>0)>=.10
    stopifnot(nrow(raw)>=7000)
    y <- smooth_tpm(raw)
    ref <- baseline.norm.cl(y,min.cells=10,n.cores=1)
    if (ref$WNS=="unclassified.prediction") {
        ref <- baseline.GMM(y,max.normal=5,mu.cut=.05,Nfraq.cut=.99,RE.before=ref,n.cores=1)
    }
    k <- ref$cl
    # The reference implementation drops matrix dimensions for singleton clusters.
    # Use the same training hierarchy, cut more coarsely until each cluster is estimable.
    if (min(table(k))<2) {
        hc <- hclust(dist(t(y)),method="ward.D2")
        while (min(table(k))<2) k <- cutree(hc,k=max(k)-1)
    }
    rel <- (y-ref$basel)[keep,,drop=FALSE]
    z <- a[keep,]
    for (q in c(.1,.05,.025)) {
        fit <- CNA.MCMC(k,rel,bins=25,cut.cor=q,n.cores=1)
        if (length(fit$breaks)>=25) break
    }
    stopifnot(length(fit$breaks)>=25)
    # CopyKAT bins use consecutive chrompos as endpoints and gene midpoints.
    ends <- DNA.hg20$chrompos[DNA.hg20$chrom==9]
    right <- min(ends[ends>=21995301])
    left <- max(ends[ends<right])
    stopifnot(left<21967752)
    mid <- (z$start_position+z$end_position)/2
    loc <- which(z$chromosome_name==9 & mid>=left & mid<=right)
    if (length(loc)==0) stop("No eligible gene in CDKN2A bin")
    list(genes=rownames(raw),keep=keep,base=ref$basel,median_base=rowMedians(y),breaks=fit$breaks,
         loc=loc,bin=c(left,right),members=as.character(z$hgnc_symbol[loc]),
         q=q,warning=ref$WNS,reference_size=length(ref$preN))
}

project_copy <- function(m,x,check=FALSE) {
    x <- x[m$genes,,drop=FALSE]
    stopifnot(all(is.finite(x)),min(x)>=0)
    smooth <- smooth_tpm(x)
    score <- function(base) {
    y <- (smooth-base)[m$keep,,drop=FALSE]
    # Conditional expectation of the same Gamma posterior as CNA.MCMC's
    # 1,000-draw MCpoissongamma estimate. Avoid RNG/order dependence at prediction.
    z <- exp(y)
    p <- matrix(NA_real_,nrow(y),ncol(y))
    for (i in seq_len(length(m$breaks)-1)) {
        j <- m$breaks[i]:m$breaks[i+1]
        s <- colSums(z[j,,drop=FALSE])
        mu <- (s+pmax(.001,s/length(j)))/(1+length(j))
        p[j,] <- rep(log(mu),each=length(j))
    }
    stopifnot(all(is.finite(p)))
    colMedians(p[m$loc,,drop=FALSE])-colMeans(p)
    }
    if (check) return(list(scores=score(m$base),median_scores=score(m$median_base)))
    score(m$base)
}

if (args[2]=="fixture") {
    g <- unique(as.character(full.anno$hgnc_symbol))
    g <- g[!is.na(g) & nchar(g)>0]
    g <- unique(c(g[seq(1,length(g),by=3)],as.character(full.anno$hgnc_symbol[
        full.anno$chromosome_name==9 & abs(full.anno$start_position-21980000)<1e6])))
    loc <- match(g,full.anno$hgnc_symbol)
    arm <- full.anno$chromosome_name[loc]==9
    x <- matrix(rexp(length(g)*34,rate=.15),ncol=34,dimnames=list(g,paste0("x",1:34)))
    x[arm,c(1:16,33)] <- .04*x[arm,c(1:16,33)]
    x[full.anno$chromosome_name[loc]==7,1:16] <- 6*x[full.anno$chromosome_name[loc]==7,1:16]
    m <- fit_copy(x[,1:32])
    scores <- project_copy(m,x[,33:34])
    one <- project_copy(m,x[,33,drop=FALSE])
    stopifnot(abs(scores[1]-one)<1e-9, scores[1]<scores[2])
    jsonlite::write_json(list(scores=scores,retained=sum(m$keep),segments=length(m$breaks)-1,
       genes_in_bin=m$members,bin=m$bin,independent_projection=TRUE,
       cell_cycle_excluded=intersect(c("CDKN2A","CDKN2B","MTAP"),as.character(cyclegenes[[1]])),
       R=R.version.string,versions=lapply(c("MCMCpack","dlm","mixtools","parallelDist"),function(x)
       paste(x,packageVersion(x)))),args[3],auto_unbox=TRUE,digits=12,pretty=TRUE)
} else if (args[2] %in% c("fit","apply")) {
    names <- readLines(args[4],warn=FALSE)
    n <- length(names)
    data <- readBin(args[5],"double",n=file.size(args[5])/8,size=8,endian="little")
    stopifnot(length(data)%%n==0)
    x <- matrix(data,nrow=n,dimnames=list(names,paste0("s",seq_len(length(data)/n))))
    if (args[2]=="fit") {
        tr <- scan(args[7],quiet=TRUE)
        m <- fit_copy(x[,tr,drop=FALSE])
        saveRDS(m,args[6])
    } else {
        m <- readRDS(args[6])
    }
    res <- project_copy(m,x,check=TRUE)
    jsonlite::write_json(c(res,list(retained=sum(m$keep),segments=length(m$breaks)-1,
        genes_in_bin=m$members,reference_size=m$reference_size,warning=m$warning,
        bin=m$bin,q=m$q)),args[3],auto_unbox=TRUE,digits=14)
} else {
    stop("Unknown mode")
}
