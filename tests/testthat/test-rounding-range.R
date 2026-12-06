test_that("a rounded midpoint is refined for sample statistics and for full laws", {
  for (e in c(150L, 300L, 800L)) {
    a <- (1 + 3 * 2^-52) * 2^-e
    # 6*a is exactly halfway between two doubles. The true UC LR
    # -6*log(1-a) lies just above it. The upper neighbor is known exactly.
    lr <- 0x1.8000000000005p+2 * 2^-e
    lp <- -lr / 2
    x <- integer(3L)
    expect_identical(lr_uc_stat(x, a), lr)
    expect_identical(backtest_lr(x, a, "uc")$stat, lr)
    expect_identical(backtest_all(x, a)$uc$stat, lr)
    uc <- lr_uc_dist(3L, a)
    expect_identical(uc$LR[1L], lr)
    expect_identical(uc$log_prob[1L], lp)
    for (first in 0:1) {
      y <- c(first, x)
      expect_identical(lr_cc_stat(y, a), lr)
      expect_identical(backtest_lr(y, a, "cc")$stat, lr)
      cc <- lr_cc_dist(4L, a, first = first)
      expect_identical(cc$LR_cc[1L], lr)
      expect_identical(cc$log_prob_cc[1L], lp)
    }
  }
})

test_that("public calculations and the cache are independent of MPFR settings", {
  saved <- Rmpfr::.mpfr_erange()
  on.exit(Rmpfr::.mpfr_erange_set(names(saved), saved))
  a <- 2^-600
  x <- integer(3L)
  # Use a distinct cache key for the cold-cache run. Set its expected
  # statistic from an independent likelihood calculation before narrowing.
  rate <- 1/5
  z <- c(1L, rep.int(0L, 4L))
  true_rate <- Rmpfr::mpfr(1L, 384L)/5L
  model <- Rmpfr::mpfr(rate, 384L)
  expected <- as.numeric(2*(log(true_rate/model) + 4*log((1-true_rate)/(1-model))))
  fresh <- new.env(parent = emptyenv())
  fresh$entries <- 0L
  local_mocked_bindings(small_cache = fresh)
  Rmpfr::.mpfr_erange_set(c("Emin","Emax"), c(-64L, 8L))
  restricted <- Rmpfr::.mpfr_erange()
  expect_identical(backtest_lr(z, rate, "uc")$stat, expected)
  expect_identical(pval_lr_uc(3*a, 3L, a), 1)
  expect_identical(pval_lr_cc(3*a, 3L, a, first = 0L), 1)
  expect_identical(lr_uc_stat(x, a), 6*a)
  expect_identical(lr_cc_stat(x, a), 4*a)
  ans <- backtest_all(x, a)
  expect_identical(ans$cc$pval, 1)
  expect_identical(ans$uc$status, "ok")
  expect_identical(lr_uc_dist(3L, a)$log_prob[1L], -3*a)
  expect_identical(lr_cc_dist(3L, a, first = 0L)$log_prob_cc[1L], -2*a)
  expect_identical(Rmpfr::.mpfr_erange(), restricted)
  expect_error(lr_cc_dist(100000L, a, first = 0L), "Too many terminal states")
  expect_identical(Rmpfr::.mpfr_erange(), restricted)
  Rmpfr::.mpfr_erange_set(names(saved), saved)
  expect_identical(backtest_lr(z, rate, "uc")$stat, expected)
  expect_identical(lr_uc_stat(z, rate), expected)
})

test_that("log probabilities include exact endpoints and mixed denominators", {
  mass <- gmp::as.bigq(c(0L, 1L, 3L, 1L), c(3L, 5L, 4L, 1L))
  want <- c(-Inf, as.numeric(-log(Rmpfr::mpfr(5L,256L))),
            as.numeric(log(Rmpfr::mpfr(3L,256L)/4L)), 0)
  expect_identical(log_mass(mass), want)
  expect_identical(1/log_mass(gmp::as.bigq(1L)), Inf)
})

test_that("a logarithm on either side of halfway to zero rounds correctly", {
  t <- gmp::as.bigq(1L, gmp::as.bigz(2L)^1076L)
  # 2*log(1+t) < 2*t < 2*log(1+t+t^2) at the binary64 midpoint.
  lr <- rounded_lr(c(1+t, 1+t+t^2))
  expect_identical(lr, c(0, 2^-1074))
  expect_identical(1/lr[1L], Inf)
  t <- 2L*t
  lp <- log_mass(c(1-t, 1-t+t^2))
  expect_identical(lp, c(-2^-1074, -0.0))
  expect_identical(1/lp[2L], -Inf)
})
