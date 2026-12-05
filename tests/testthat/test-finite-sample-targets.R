test_that("IND conditions on the observed number of exceptions", {
  # With two hits in four positions, only 0101 and 1010 attain the maximum.
  x <- c(0L, 1L, 0L, 1L)
  for (alpha in c(0.01, 0.05)) {
    one <- backtest_lr(x, alpha, "ind")
    all <- backtest_all(x, alpha)$ind
    expect_equal(c(one$pval, all$pval), rep(2 / choose(4, 2), 2))
  }
})

test_that("CC uses the transition likelihood and conditions on the actual first hit", {
  # All three successors are zero. The fitted likelihood is one in both cases.
  # Enumerating the eight possible suffixes gives right tails of 37/64 and 46/64.
  for (first in 0:1) {
    x <- c(first, 0L, 0L, 0L)
    one <- backtest_lr(x, 1/4, "cc")
    all <- backtest_all(x, 1/4)$cc
    expect_equal(c(one$stat, all$stat), rep(-6 * log(3/4), 2))
    expect_equal(c(one$pval, all$pval), rep(c(37, 46)[first + 1L] / 64, 2))
  }
})

test_that("both UC entry points retain the observed binomial atom", {
  x <- c(rep(1L, 20L), integer(230L))
  # The LR rejection tail consists of counts 0:6 and 20:250.
  tail <- pbinom(6, 250, 0.05) + pbinom(19, 250, 0.05, lower.tail = FALSE)
  one <- backtest_lr(x, 0.05, "uc")
  all <- backtest_all(x, 0.05)$uc
  expect_equal(c(one$pval, all$pval), rep(tail, 2), tolerance = 1e-12)
  expect_identical(c(one$reject, all$reject), c(FALSE, FALSE))
})

test_that("standalone UC includes equal minima at different hit counts", {
  # Under symmetry at alpha = 1/2, counts 3 and 4 tie at the minimum.
  for (k in 3:4) {
    x <- c(rep(1L, k), integer(7L - k))
    expect_equal(backtest_lr(x, 1/2, "uc")$pval, 1, tolerance = 1e-14)
  }
})

test_that("UC makes a strict decision at and on both sides of an attainable level", {
  # P(K >= 3) = 13/256 exactly. These three inputs are adjacent binary doubles.
  level <- 13/256
  x <- c(1L, 1L, 1L, 0L)
  for (step in -1:1) {
    sig <- level + step * 2^(-57)
    one <- backtest_lr(x, 1/4, "uc", sig = sig)
    all <- backtest_all(x, 1/4, sig = sig)$uc
    expect_identical(c(one$reject, all$reject), rep(step > 0L, 2))
  }
})

test_that("a literal UC cutoff below the zero-hit LR includes the zero-hit atom", {
  # 5.0251679267505 is strictly below -500 log(.99). The other tail is K >= 7.
  tail <- dbinom(0, 250, 0.01) + pbinom(6, 250, 0.01, lower.tail = FALSE)
  expect_equal(pval_lr_uc(5.0251679267505, 250, 0.01), tail, tolerance = 1e-12)
})

test_that("a single observation contributes to UC and supplies no transitions", {
  all <- backtest_all(1L, 1/4)
  expect_equal(c(all$uc$stat, all$uc$pval), c(-2 * log(1/4), 1/4))
  expect_equal(c(all$ind$stat, all$ind$pval), c(0, 1))
  expect_equal(c(all$cc$stat, all$cc$pval), c(0, 1))
})

test_that("valid extreme model probabilities and small positive tails are preserved", {
  expect_equal(lr_uc_stat(1L, 1e-20), -2 * log(1e-20), tolerance = 1e-13)
  # Given the initial hit, 19 further hits uniquely maximize the CC ratio.
  # Compare on the log scale so that zero cannot pass an absolute-tolerance check.
  x <- rep(1L, 20L)
  expect_equal(log(backtest_lr(x, .01, "cc")$pval), 19 * log(.01), tolerance = 1e-13)
  expect_equal(backtest_lr(x, .01, "ind")$pval, 1, tolerance = 1e-14)
})

test_that("both IND entry points return a probability within its mathematical bounds", {
  x <- integer(5L)
  p <- c(backtest_lr(x, 0.05, "ind")$pval, backtest_all(x, 0.05)$ind$pval)
  expect_true(all(is.finite(p) & p >= 0 & p <= 1))
})

test_that("a theoretical zero LR is reported as positive zero", {
  # With alpha = 1/4, one hit in four observations exactly matches the null MLE.
  lr <- lr_uc_stat(c(1L, 0L, 0L, 0L), 1/4)
  expect_identical(1 / lr, Inf)
})

test_that("public backtests reject nonbinary hits and invalid significance levels", {
  expect_error(backtest_all(c(0L, 2L, 0L), .05))
  expect_error(backtest_lr(c(0L, 1L, 0L), .05, "uc", sig = 1.1))
})

test_that("reported statistics and tails agree with the 300-observation reference", {
  # This path has the README transition counts (285,7,7,0) and starts at zero.
  x <- c(rep(c(0L, 1L), 7L), integer(286L))
  observed <- backtest_all(x, 0.05)
  expected <- list(
    uc  = c(5.552528517915678, 0.02531680507524617),
    ind = c(0.3356485914082014, 323219756593 / 336987996345),
    cc  = c(5.832890067314031, 0.04509756092136256)
  )
  for (type in names(expected)) {
    single <- backtest_lr(x, 0.05, type)
    joint <- observed[[type]]
    expect_equal(c(single$stat, single$pval), expected[[type]], tolerance = 1e-12)
    expect_equal(c(joint$stat, joint$pval), expected[[type]], tolerance = 1e-12)
  }
})
