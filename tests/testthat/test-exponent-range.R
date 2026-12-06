test_that("finite LR statistics and log masses survive MPFR exponent limits", {
  # A modest exponent ceiling reproduces the million-observation boundary
  # on every CRAN platform. Restore the caller's setting even on failure.
  with_small_emax <- function(code) {
    previous <- Rmpfr::.mpfr_erange()[["Emax"]]
    on.exit(Rmpfr::.mpfr_erange_set("Emax", previous))
    Rmpfr::.mpfr_erange_set("Emax", 2048L)
    force(code)
  }
  x <- rep.int(1L, 24L)
  a <- 2^-100
  den <- gmp::as.bigz(2L)^3200L
  num <- c(den %/% 3L, den - den %/% 7L, den)
  ref <- as.numeric(log(Rmpfr::mpfr(num, 256L) / Rmpfr::mpfr(den, 256L)))
  # Fractions on both sides of 2 stress the normalized log and log1p paths.
  ratios <- gmp::as.bigq(c(3L * den + 1L, 5L * den - 1L), 2L * den)
  ref_lr <- as.numeric(2L * log(Rmpfr::mpfr(ratios, 256L)))
  with_small_emax({
    expect_identical(log_probabilities(num, den), ref)
    expect_identical(as.numeric(wide_lr(ratios)), ref_lr)
    for (type in c("uc", "cc")) {
      m <- length(x) - as.integer(type == "cc")
      logp <- as.numeric(-Rmpfr::mpfr(100L * m, 256L) * log(Rmpfr::mpfr(2L, 256L)))
      z <- backtest_lr(x, a, type)
      expect_identical(z$stat, -2 * logp)
      expect_identical(z$log_pval, logp)
      expect_identical(z$pval, 0)
      expect_identical(z$status, "ok")
      expect_true(z$reject)
      expect_false(backtest_lr(x, a, type, sig = 0)$reject)
      tail_at <- if (type == "uc") function(cut) pval_lr_uc(cut, length(x), a, log.p = TRUE) else
        function(cut) pval_lr_cc(cut, length(x), a, first = x[1L], log.p = TRUE)
      expect_identical(tail_at(z$stat - 1e-10), logp)
      expect_identical(tail_at(z$stat + 1e-10), -Inf)
    }
    laws <- lr_cc_dist(length(x), a, first = 1L)
    expect_identical(tail(laws$log_prob_cc, 1L), backtest_lr(x, a, "cc")$log_pval)
    expect_true(all(is.finite(c(laws$log_prob_uc, laws$log_prob_cc))))
  })
})
