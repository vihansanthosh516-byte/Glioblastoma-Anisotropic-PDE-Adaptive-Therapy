# Runs the unchanged verify_deposit() of CADE 6.0.0 on the tables written by rowfix_vs_cade.py. Arguments: CADE R file, job folder
a <- commandArgs(TRUE)
suppressWarnings(source(a[1], encoding = "UTF-8"))
rd <- function(f, n, m) matrix(readBin(f, "double", n * m), n, m)
for (d in list.dirs(a[2], recursive = FALSE)) {
  s <- scan(file.path(d, "size.txt"), quiet = TRUE)
  I <- rd(file.path(d, "table.bin"), s[1], s[2]); R <- rd(file.path(d, "reference.bin"), s[3], s[4])
  r <- tryCatch(verify_deposit(I, reference_intensity = R, checks = "A2"), error = function(e) conditionMessage(e))
  if (is.character(r)) { out <- c("stopped", "NA", r); pi <- integer(0) } else {
    out <- c(r$verdict, format(r$a2$rho, digits = 4), r$permutation$reason); pi <- r$permutation$pi }
  writeLines(gsub("[\r\n]+", " ", out), file.path(d, "answer.txt"))
  writeBin(as.integer(pi), file.path(d, "pi.bin"))
}
