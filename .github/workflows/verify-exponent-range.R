suppressPackageStartupMessages(library(ExactVaRTest))
stopifnot(as.character(packageVersion("ExactVaRTest"))=="0.3.0")
x <- rep.int(1L, 2^20 + 1L)
alpha <- 2^-1024
for (type in c("uc", "cc")) {
  trials <- length(x) - as.integer(type == "cc")
  # Integer multiples of log(2), rounded once from 256-bit precision.
  logp <- as.numeric(-Rmpfr::mpfr(1024*trials, 256L) * log(Rmpfr::mpfr(2L,256L)))
  for (sig in c(0.05, 0)) {
    bt <- backtest_lr(x, alpha, type, sig = sig)
    stopifnot(identical(bt$stat, -2*logp), identical(bt$log_pval, logp),
              identical(bt$status, "ok"), identical(bt$pval, 0), identical(bt$reject, sig > 0))
    cat(sprintf("%s sig=%.2g LR=%.17g log_p=%.17g p=%g reject=%s status=%s\n",
                type,sig,bt$stat,bt$log_pval,bt$pval,bt$reject,bt$status))
    gc()
  }
}
