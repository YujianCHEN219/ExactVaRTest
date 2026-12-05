# Run from the repository root with this development version installed.
library(ExactVaRTest)

# c is the largest attainable LR with inclusive upper tail at least sig.
# At lo the tail is >= sig, at hi it is < sig. The table prints c once
# every number in the bracket rounds to the same four-decimal value.
critical_lr <- function(tail, sig) {
  rejects <- function(cutoff) {
    p <- tail(cutoff)
    # A displayed equality could hide rounding in either direction.
    # This fixed grid is certified using strictly separated comparisons.
    if (p == sig) stop("Rounded tail equals sig; the bracket needs exact review.")
    p < sig
  }
  lo <- 0
  hi <- 1
  while (!rejects(hi)) hi <- 2 * hi
  while (round(lo, 4) != round(hi, 4)) {
    mid <- (lo + hi) / 2
    if (mid == lo || mid == hi) stop("Critical value straddles a rounding boundary.")
    if (rejects(mid)) hi <- mid else lo <- mid
  }
  round(lo, 4)
}

grid <- expand.grid(sig = c(0.10, 0.05, 0.01),
                    alpha = c(0.005, 0.01, 0.025, 0.05),
                    n = c(250L, 500L, 750L, 1000L))
# For these illustrative IND strata, use nearest integer, halves upwards.
grid$k <- as.integer(floor(grid$n * grid$alpha + 0.5))
grid$ind <- grid$cc_first0 <- grid$cc_first1 <- NA_real_
for (i in seq_len(nrow(grid))) {
  n <- grid$n[i]
  k <- grid$k[i]
  alpha <- grid$alpha[i]
  sig <- grid$sig[i]
  grid$ind[i] <- critical_lr(function(t) pval_lr_ind(t, n, k = k), sig)
  grid$cc_first0[i] <- critical_lr(function(t) pval_lr_cc(t, n, alpha, first = 0L), sig)
  grid$cc_first1[i] <- critical_lr(function(t) pval_lr_cc(t, n, alpha, first = 1L), sig)
}
write.csv(grid[c("n", "alpha", "k", "sig", "ind", "cc_first0", "cc_first1")],
          "inst/extdata/critical-values.csv", row.names = FALSE)
