test_that("conditional low-level calls require named calibration information", {
  expect_error(lr_ind_dist(8, .05), "k =")
  expect_error(pval_lr_ind(0, 8, .05), "k =")
  expect_error(lr_cc_dist(8, .05), "first =")
  expect_error(pval_lr_cc(0, 8, .05), "first =")
  expect_error(lr_ind_dist(8, .05, 0, 2), "by name")
  expect_error(pval_lr_cc(0, 8, .05, 0, 1), "by name")
  expect_error(lr_ind_dist(8, k = 2.5), "integer")
  expect_error(lr_ind_dist(8, k = 9), "integer")
  expect_error(lr_cc_dist(8, first = NA_real_), "first")
  expect_error(lr_cc_dist(8, first = 2), "first")
  expect_error(lr_uc_dist(2.5), "integer")
  expect_error(lr_uc_dist(.Machine$integer.max), "integer")
  expect_error(lr_uc_dist(2, 0), "alpha")
  expect_error(lr_uc_stat(c(1, NA)), "binary")
  expect_error(pval_lr_uc(NaN, 5), "cutoff")
  expect_error(pval_lr_uc(0, 5, log.p = 2), "log.p")
  expect_error(backtest_all(1, prune_threshold = -1), "prune_threshold")
})

test_that("IND and CC validate the engine even when the tail is known", {
  for (cut in c(-1, 0, Inf)) {
    expect_error(pval_lr_ind(cut, 12, k = 3, engine = "invalid"), "cpp")
    expect_error(pval_lr_cc(cut, 12, first = 0, engine = "invalid"), "cpp")
  }
  for (k in c(0, 12)) {
    expect_error(pval_lr_ind(1, 12, k = k, log.p = TRUE, engine = "invalid"), "cpp")
  }
  expect_error(pval_lr_cc(1, 1, first = 1, log.p = TRUE, engine = "invalid"), "cpp")
  expect_error(pval_lr_cc(1e4, 12, first = 0, engine = "invalid"), "cpp")

  for (engine in c("auto", "cpp", "R")) {
    expect_identical(pval_lr_ind(0, 12, k = 3, engine = engine), 1)
    expect_identical(pval_lr_cc(Inf, 12, first = 0, log.p = TRUE, engine = engine), -Inf)
  }
})

test_that("pruning is retired without silently changing old positional arguments", {
  expected <- backtest_all(c(0, 1, 0), .5)
  expect_warning(old <- backtest_all(c(0, 1, 0), .5, .05, .3), "ignored")
  expect_identical(old, expected)
  expect_true(all(vapply(old[1:3], function(z) z$pval > 0, TRUE)))
})

test_that("both engines give exact atom weights and honor literal cutoffs", {
  for (engine in c("cpp", "R")) {
    ind <- lr_ind_dist(4L, k = 2L, engine = engine)
    expect_identical(ind$prob, c(2/3, 1/3))
    expect_equal(ind$LR, 2 * log(c(27/16, 27/4)), tolerance = 1e-14)
    expect_identical(pval_lr_ind(2, 4L, k = 2L, engine = engine), 1/3)
    for (first in 0:1) {
      cc <- lr_cc_dist(4, .25, first = first, engine = engine)
      weights <- if (first == 0L) c(9,18,27,6,3,1) else c(18,27,3,6,9,1)
      expect_identical(cc$prob_cc, weights / 64)
      # -6*log(3/4) is strictly between these representable thresholds.
      tail <- c(37, 46)[first + 1L] / 64
      expect_identical(pval_lr_cc(1.726092434710685, 4, .25, first = first,
                                  engine = engine), tail)
      expect_identical(pval_lr_cc(1.726092434710686, 4, .25, first = first,
                                  engine = engine), tail - 27/64)
      uc <- lr_uc_dist(4, .25)
      expect_identical(cc$prob_uc, uc$prob[order(uc$LR)])
    }
  }
})

test_that("nearly tied supports retain their distinct masses", {
  a <- 0.5 + 2^-53
  low <- backtest_lr(c(rep(1, 4), rep(0, 3)), a)
  high <- backtest_lr(c(rep(1, 3), rep(0, 4)), a)
  expect_true(low$stat < high$stat)
  expect_identical(low$pval, 1)
  expect_equal(high$pval, 1 - dbinom(4, 7, a), tolerance = 1e-15)
  expect_gt(lr_uc_stat(c(1L, integer(39L)), .025), 0)
})

test_that("underflow, true zero, and a rounded decision boundary are distinguishable", {
  x <- rep(1L, 200L)
  z <- backtest_lr(x, .01, "uc")
  expect_identical(z$pval, 0)
  expect_equal(z$log_pval, 200 * log(.01))
  expect_identical(z$status, "ok")
  expect_true(z$reject)
  expect_output(print(z), "below double range")
  expect_identical(pval_lr_uc(Inf, 200L, .01, log.p = TRUE), -Inf)
  expect_identical(pval_lr_uc(-Inf, 200L, .01, log.p = TRUE), 0)
  # The rounded double 1/3 is strictly below the exact rational p-value.
  expect_false(backtest_lr(c(0, 1, 0, 1), type = "ind", sig = 1/3)$reject)
  expect_true(backtest_lr(c(0, 1, 0, 1), type = "ind", sig = 1/3 + 2^-54)$reject)
  expect_identical(prob_fraction(gmp::as.bigz(c(1L, 3L)), gmp::as.bigz(2L)^1075L),
                   c(0, 2 * 2^-1074))
})

test_that("unavailable transition calibrations keep UC and give no decision", {
  local_mocked_bindings(prefix_states_cpp = function(...) list(count = character()))
  x <- rep(0:1, 7L)
  expect_warning(one <- backtest_lr(x, .25, "ind"), "calibration unavailable")
  expect_identical(one$status, "unavailable")
  expect_identical(one$reject, NA)
  expect_true(is.na(one$pval) && is.finite(one$stat))
  expect_output(print(one), "unavailable")
  all <- suppressWarnings(backtest_all(x, .25))
  expect_identical(c(all$ind$status, all$cc$status), rep("unavailable", 2))
  expect_identical(all$uc$pval, backtest_lr(x, .25, "uc")$pval)
  expect_true(is.na(all$ind$reject) && is.na(all$cc$reject))
  expect_output(print(all), "unavailable")
})

test_that("the length-1500 all-hit endpoint is represented by full counts", {
  for (engine in c("cpp", "R")) {
    tab <- dp_tables(1500L, 1500L, 1L, engine)$tab
    expect_equal(as.integer(tab), c(0L, 0L, 0L, 1499L))
  }
  x <- rep(1L, 1500L)
  expect_identical(backtest_lr(x, .99, "ind")$pval, 1)
  expect_equal(lr_cc_stat(x, .99), -2998 * log(.99))
})


test_that("the UC marginal inside CC preserves its ordered aggregated support", {
  uc <- lr_uc_dist(3L, .5)
  cc <- lr_cc_dist(3L, .5, first = 1L)
  expect_length(uc$LR, 4L)
  expect_equal(cc$LR_uc, uc$LR[c(2L, 1L)])
  expect_identical(cc$prob_uc, c(.75, .25))
})
