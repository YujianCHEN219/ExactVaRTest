suppressPackageStartupMessages(library(ExactVaRTest))
stopifnot(as.character(packageVersion("ExactVaRTest")) == "0.3.0")
ns <- asNamespace("ExactVaRTest")
two <- gmp::as.bigz(2L)
logtwo <- log(Rmpfr::mpfr(2L, 256L))
alpha <- 2^-1024
for (n in c(2^20 + 1, 2^21 - 1, 2^21, 2^21 + 1)) {
  x <- rep.int(1L, n)
  for (type in c("uc", "cc")) {
    m <- n - as.integer(type == "cc")
    lp <- as.numeric(-Rmpfr::mpfr(1024 * m, 256L) * logtwo)
    stat <- if (type == "uc") lr_uc_stat(x, alpha) else lr_cc_stat(x, alpha)
    stopifnot(identical(stat, -2*lp))
    for (sig in c(0, 2^-1074, 0.05)) {
      bt <- backtest_lr(x, alpha, type, sig = sig)
      stopifnot(identical(bt$stat, stat), identical(bt$log_pval, lp),
                identical(bt$status, "ok"), identical(bt$pval, 0), identical(bt$reject, sig > 0))
    }
    cat(sprintf("n=%.0f %s LR=%.17g log_p=%.17g p=0 status=ok decisions(0,tiny,.05)=F,T,T\n",
                n,type,stat,lp))
  }
}
rm(x)
invisible(gc())
for (m in c(2^20, 2^21, 2^24, .Machine$integer.max-2L)) {
  lp <- as.numeric(-Rmpfr::mpfr(1024*m,256L)*logtwo)
  for (f in list(function(cut, log.p) pval_lr_uc(cut,m,alpha,log.p),
                 function(cut, log.p) pval_lr_cc(cut,m+1L,alpha,first=0L,log.p=log.p),
                 function(cut, log.p) pval_lr_cc(cut,m+1L,alpha,first=1L,log.p=log.p))) {
    stopifnot(identical(f(-2*lp-1, TRUE), lp), identical(f(-2*lp+1, TRUE), -Inf),
              identical(f(-2*lp-1, FALSE), 0), identical(f(-2*lp+1, FALSE), 0))
  }
  cat(sprintf("literal cutoffs on both sides, UC and CC(0,1), m=%.0f passed\n",m))
}
# Directly exercise wide-integer operations, independently of the unique-path shortcut.
# Build one integer of width 2^31+1. Process each operation separately for small runners.
den <- (two^1024L)^(2^21)
ref <- as.numeric(-Rmpfr::mpfr(2^31,256L)*logtwo)
stopifnot(identical(as.numeric(ns$fraction_log(gmp::as.bigz(1L),den,128L)),ref))
invisible(gc())
stopifnot(identical(ns$prob_fraction(gmp::as.bigz(1L),den),0))
cat("direct 2147483649-bit denominator, finite log and positive-zero rounding passed\n")
