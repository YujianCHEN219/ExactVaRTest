test_that("prefix DP and factored DP give the full exact integer count of every requested table", {
  for (n in c(1:12, 72L, 251L)) {
    totals <- if (n < 20L) 0:n else c(0L, 2L, n %/% 2L, n - 2L, n)
    tab <- run_tables(n, totals, 0:1, "cpp")
    ways <- function(v,r) gmp::chooseZ(pmax(0L,v-1L),pmax(0L,r-1L))
    want <- ways(tab[,5L],tab[,6L]) * ways(n-tab[,5L],tab[,7L])
    for (engine in c("cpp", "R")) {
      expect_true(all(path_counts(tab, n, engine) == want))
    }
    # Force the prefix implementation even if a large mixed request would
    # select the factored DP. Tests both end bits and multi-limb carry.
    f <- tab[,6L] - tab[,2L]
    for (first in unique(f)) {
      i <- which(f == first)
      got <- prefix_counts_cpp(n,first,tab[i,5L],tab[i,6L],tab[i,6L]-tab[i,3L])
      expect_true(all(gmp::as.bigz(got) == want[i]))
    }
  }
})

test_that("factored DP handles distant sparse rows, and legacy pruning keeps rare tails", {
  v <- c(2L, 241L, 247L, 305L, .Machine$integer.max-2L)
  r <- c(1L, 99L, 98L, 106L, 4L)
  expect_true(all(composition_dp(v,r) == gmp::chooseZ(v-1L,r-1L)))
  # With the first observation fixed at one and alpha<1/2, only an
  # all-one suffix attains this maximum statistic.
  x <- rep(1L,12L)
  a <- 1/64
  z <- backtest_lr(x,a,"cc")
  expect_identical(z$pval,a^11)
  expect_warning(legacy <- backtest_lr(x,a,"cc",prune_threshold=1e-15),"ignored")
  expect_identical(legacy,z)
  expect_error(prefix_counts_cpp(3L,1L,0L,0L,0L),"Invalid")
  expect_error(prefix_counts_cpp(3L,0L,1L,integer(),1L),"Invalid")
})
