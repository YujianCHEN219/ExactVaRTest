test_that("binary prefixes survive multiple block divisions with mixed widths", {
  two <- gmp::as.bigz(2L)
  k <- c(1L, 3L, 67L, 97L, 132L, 176L, 219L, 301L)
  x <- c(two^k - 1L, two^k, two^k + 1L, gmp::as.bigz(0L))
  digits <- as.character(x, b = 2L)
  for (block in c(8L, 27L, 64L)) {
    z <- integer_mantissa(x, 64L, block)
    ref <- Rmpfr::mpfr(paste0("0.", substr(digits, 1L, 68L)), 64L, base = 2L)
    expect_identical(z$exponent, as.double(nchar(digits)))
    expect_true(all(z$value == ref))
  }
})

test_that("binary64 probabilities round halfway values to even", {
  two <- gmp::as.bigz(2L)
  den <- two^1075L
  tiny <- 2^-1074
  expect_identical(prob_fraction(gmp::as.bigz(0:5), den), c(0,0,tiny,2*tiny,2*tiny,2*tiny))
  d <- two^54L
  expect_identical(prob_fraction(d - 0:4, d), c(1,1,1-2^-53,1-2^-52,1-2^-52))
  expect_identical(1 / prob_fraction(1L, den), Inf)
})

test_that("unique-maximum tail and numeric cutoffs respect the fixed first hit", {
  for (alpha in c(0.25, 0.75)) {
    bit <- as.integer(alpha < 0.5)
    x <- c(1L-bit, rep.int(bit, 1075L))
    lp <- as.numeric(-2150L * log(Rmpfr::mpfr(2L, 256L)))
    result <- backtest_lr(x, alpha, "cc", sig = 2^-1074)
    expect_identical(result$stat, -2*lp)
    expect_identical(result$log_pval, lp)
    expect_identical(result$pval, 0)
    expect_true(result$reject)
    expect_false(backtest_lr(x, alpha, "cc", sig = 0)$reject)
    expect_identical(pval_lr_cc(-2*lp-1, length(x), alpha, first = x[1L], log.p = TRUE), lp)
    expect_identical(pval_lr_cc(-2*lp+1, length(x), alpha, first = x[1L], log.p = TRUE), -Inf)
    expect_null(endpoint_log_mass(1075L, alpha, cutoff = -2*lp - 3))
    expect_null(endpoint_log_mass(1075L, alpha, hits = 1L))
  }
  expect_null(endpoint_log_mass(1074L, .25, hits = 1074L))
  expect_null(endpoint_log_mass(1075L, .50, hits = 1075L))
})

test_that("atom accumulation is invariant to chunk boundaries inside ties", {
  a <- gmp::as.bigq(1L, 4L)
  # Four ordered paths, in two atoms. Their probabilities are 1,3,3,9 / 16.
  h <- c(0L, 1L, 1L, 2L)
  paths <- gmp::as.bigz(rep(1L, 4L))
  group <- list(order = 4:1, end = c(3L, 4L))
  expected <- list(prob = c(7, 9)/16, log_prob = log(c(7, 9)/16))
  for (chunk in 1:4)
    expect_equal(bernoulli_atoms(a, 2L, h, paths, group, chunk), expected, tolerance = 1e-15)
  expect_error(mass_chunk_size(gmp::as.bigz(2L)^1024L, 2^25), "byte-vector")
})
