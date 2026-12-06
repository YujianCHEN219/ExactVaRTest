test_that("both forward engines generate the complete reachable law from the seed", {
  for (n in c(1:10,65L,130L)) for (first in 0:1) {
    k <- if (n <= 10L) first+seq.int(0L,n-1L) else c(2L,n%/%2L,n-2L)
    for (engine in c("cpp", "R")) {
      law <- dp_tables(n,k,first,engine)
      tab <- law$tab
      h <- first+tab[,2L]+tab[,4L]
      last <- first+tab[,2L]-tab[,3L]
      expect_true(all(rowSums(tab)==n-1L) && all(last %in% 0:1) &&
                  all(law$paths > 0L) && !anyDuplicated(as.data.frame(tab)))
      for (j in k)
        expect_true(sum(law$paths[h==j]) == gmp::chooseZ(n-1L,j-first))
      # Independent closed forms are confined to this test oracle.
      ways <- function(v,r) gmp::chooseZ(pmax(0L,v-1L),pmax(0L,r-1L))
      one <- tab[,2L]+first
      zeros <- tab[,3L]+1L-first
      expect_true(all(law$paths == ways(h,one)*ways(n-h,zeros)))
    }
  }
})

test_that("the same forward engine can count overlapping triples with two-bit memory", {
  n <- 10L
  for (seed in 0:3) {
    initial <- c(seed%/%2L,seed%%2L)
    suffixes <- as.matrix(expand.grid(rep(list(0:1),n-2L)))
    keys <- apply(suffixes,1L,function(s) {
      x <- c(initial,s)
      triples <- sum(x[1:8]*x[2:9]*x[3:10])
      paste(sum(x),2L*x[9L]+x[10L],triples)
    })
    oracle <- table(keys)
    for (advance in list(prefix_states_R,prefix_states_cpp)) {
      z <- advance(n,2L,seed,sum(initial),sum(initial)+0:8,c(0L,0L,0L,1L))
      keys <- paste(z$hits,z$history,z$score)
      expect_setequal(keys,names(oracle))
      expect_true(all(gmp::as.bigz(z$count) == as.integer(oracle[keys])))
    }
  }
})

test_that("marginal DP retains carries, tiny tails and boundary behavior", {
  for (m in c(0L,1L,63L,64L,65L,129L,300L)) for (e in c("cpp","R"))
    expect_true(all(hit_marginal(m,e) == gmp::chooseZ(m,0:m)))
  x <- rep(1L,12L)
  z <- backtest_lr(x,1/64,"cc")
  expect_identical(z$pval,(1/64)^11)
  expect_warning(old <- backtest_lr(x,1/64,"cc",prune_threshold=1e-15),"ignored")
  expect_identical(old,z)
  expect_error(prefix_states_cpp(3L,1L,1L,1L,0L,c(1L,0L)),"Invalid")
  expect_error(prefix_states_cpp(3L,1L,1L,0L,0L,c(1L,0L)),"Invalid")
  expect_error(lr_cc_dist(100000L,first=0L),"Too many terminal")
})
