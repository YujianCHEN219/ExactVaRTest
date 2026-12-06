args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
.libPaths(c(normalizePath(args[1L]), .libPaths()))
suppressPackageStartupMessages(library(ExactVaRTest))
stopifnot(normalizePath(dirname(find.package("ExactVaRTest"))) == normalizePath(args[1L]),
          as.character(packageVersion("ExactVaRTest")) == "0.3.0")

verify <- function() {
  old <- Rmpfr::.mpfr_erange()
  on.exit(Rmpfr::.mpfr_erange_set(names(old), old))
  x <- c(1L, rep.int(0L, 9L))
  p <- Rmpfr::mpfr(1L, 512L)/10L
  a <- Rmpfr::mpfr(.1, 512L)
  ref <- as.numeric(2*(log(p/a)+9*log((1-p)/(1-a))))
  for (limits in list(c(-128L, 64L), c(-64L, 8L), c(-4L, 4L))) {
    Rmpfr::.mpfr_erange_set(c("Emin","Emax"), limits)
    active <- Rmpfr::.mpfr_erange()
    rate <- 2^-600
    uc <- pval_lr_uc(3*rate,3L,rate)
    cc <- pval_lr_cc(3*rate,3L,rate,first=0L)
    bt <- backtest_lr(x,.1,"uc")
    stopifnot(identical(uc,1), identical(cc,1), identical(bt$stat,ref),
              identical(bt$pval,1), !bt$reject, bt$status=="ok",
              identical(Rmpfr::.mpfr_erange(), active))
    msg <- tryCatch(lr_cc_dist(100000L,.05,first=0L),error=conditionMessage)
    stopifnot(is.character(msg), grepl("Too many terminal states",msg),
              identical(Rmpfr::.mpfr_erange(), active))
    cat(sprintf("Emin=%d Emax=%d UC_cut=1 CC_cut=1 sample_LR=%.17g status=ok restored=TRUE\n",
                limits[1L],limits[2L],bt$stat))
  }
  Rmpfr::.mpfr_erange_set(names(old),old)
  stopifnot(identical(backtest_lr(x,.1,"uc")$stat, ref), identical(lr_uc_stat(x,.1),ref))
  cat("restored caller range: cold-cache and cached backtests match the independent statistic\n")
  for (e in c(150L,300L,800L)) {
    rate <- (1+3*2^-52)*2^-e
    # The linear term is exactly at a binary64 midpoint; the analytic
    # positive correction puts the LR on its upper side.
    lr <- 0x1.8000000000005p+2 * 2^-e
    atom_log <- -lr/2
    z <- integer(3L)
    b <- backtest_all(z,rate)$uc
    u <- lr_uc_dist(3L,rate)
    stopifnot(identical(b$stat,lr), identical(b$pval,1), identical(b$log_pval,0), !b$reject,
              identical(u$log_prob[1],atom_log),identical(u$LR[1],lr))
    for (first in 0:1) {
      y <- c(first,z)
      d <- lr_cc_dist(4L,rate,first=first)
      stopifnot(identical(d$log_prob_cc[1],atom_log), identical(d$LR_cc[1],lr),
                identical(backtest_lr(y,rate,"cc")$stat,lr))
    }
    cat(sprintf("midpoint rate exponent=%d both first hits: UC/CC LR and log atom correctly rounded\n", e))
  }
}
verify()
