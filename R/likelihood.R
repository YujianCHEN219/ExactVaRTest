# The floating screen only discards comparisons whose sign is certain.
# x log x and both null logs are rounded from 128-bit MPFR values. Each
# magnitude in a score is bounded by n*(1+log(n)+|log(a)|+|log(1-a)|).
# Fewer than 24 additions, products and conversions enter a comparison;
# the factor 128 covers their accumulated absolute rounding error.
score_context <- function(n, alpha) {
  j <- Rmpfr::mpfr(seq_len(n), 128L)
  a <- Rmpfr::mpfr(alpha, 128L)
  la <- as.numeric(log(a))
  lb <- as.numeric(log1p(-a))
  list(n = n, a = gmp::as.bigq(alpha),
       xlogx = c(0, as.numeric(j * log(j))), la = la, lb = lb,
       error = 128 * .Machine$double.eps * (n + 1) *
         (1 + log(n + 1) + abs(la) + abs(lb)))
}

rough_lr <- function(type, ctx, m, h, tab = NULL) {
  log_scores(type, ctx$xlogx, ctx$la, ctx$lb, m, h, tab)
}

# Both the double screen and the high-precision support use this same
# conditional log likelihood. xlogx[1] represents 0 log 0.
log_scores <- function(type, xlogx, log_hit, log_miss, m, h, tab) {
  f <- function(x) xlogx[x + 1L]
  common <- f(h) + f(m - h) - f(m)
  if (type != "ind") null <- h * log_hit + (m - h) * log_miss
  if (type == "uc") return(2L * (common - null))
  n00 <- tab[, 1L]
  n01 <- tab[, 2L]
  n10 <- tab[, 3L]
  n11 <- tab[, 4L]
  markov <- f(n00) + f(n01) - f(n00 + n01) + f(n10) + f(n11) - f(n10 + n11)
  2L * (markov - if (type == "ind") common else null)
}

# Integer powers implement 0^0 = 1 at empty cells and absent rows.
mle_ratio <- function(h, m) {
  self_power <- function(x) gmp::as.bigz(x)^x
  gmp::as.bigq(self_power(h) * self_power(m - h), self_power(m))
}

exact_ratio <- function(type, ctx, m, h, tab = NULL) {
  if (type == "uc") {
    fitted <- mle_ratio(h, m)
  } else {
    fitted <- mle_ratio(tab[, 2L], tab[, 1L] + tab[, 2L]) *
      mle_ratio(tab[, 4L], tab[, 3L] + tab[, 4L])
  }
  if (type == "ind") return(fitted / mle_ratio(h, m))
  fitted / (ctx$a^h * (1L - ctx$a)^(m - h))
}

observed_ratio <- function(s, alpha, type) {
  m <- if (type == "uc") s$n else s$n - 1L
  h <- if (type == "uc") s$k else s$k - s$first
  exact_ratio(type, list(a = gmp::as.bigq(alpha)), m, h,
              matrix(s$table, nrow = 1L))
}

# Taking log1p of the exact rational excess avoids cancellation even if
# the MLE and the target differ by less than a double's relative precision.
wide_lr <- function(ratio, bits = 128L) {
  near <- ratio <= 2L
  arg <- ratio
  arg[near] <- ratio[near] - 1L
  v <- Rmpfr::mpfr(arg, bits)
  out <- log1p(v)
  if (any(!near)) out[!near] <- log(v[!near])
  2L * out
}

# A positive logarithm of a rational cannot equal a positive binary
# rational. Increase precision until the rounded interval excludes cutoff.
# MPFR integer conversions, division, and log/log1p each round once.
# With the rational excess near 1, 16 unit roundoffs bound relative error.
at_literal <- function(ratio, cutoff) {
  if (cutoff <= 0) return(rep(TRUE, length(ratio)))
  if (cutoff == Inf) return(rep(FALSE, length(ratio)))
  bits <- 128L
  repeat {
    score <- wide_lr(ratio, bits)
    delta <- score - cutoff
    bound <- abs(score) * Rmpfr::mpfr(2L, bits)^(4L - bits)
    if (all(abs(delta) > bound)) return(as.logical(delta > 0))
    bits <- 2L * bits
  }
}

select_tail <- function(type, ctx, m, h, tab, target, threshold) {
  approx <- rough_lr(type, ctx, m, h, tab)
  inside <- approx >= threshold
  close <- which(abs(approx - threshold) <= ctx$error)
  if (length(close)) {
    ratio <- exact_ratio(type, ctx, m, h[close], tab[close, , drop = FALSE])
    inside[close] <- if (is.null(target)) at_literal(ratio, threshold) else ratio >= target
  }
  inside
}

# Round a rational mass to binary64, including subnormals and halfway
# ties. Decisions below use the original rational, even when p rounds to 0 or 1.
prob_double <- function(q) {
  prob_fraction(gmp::numerator(q), gmp::denominator(q))
}

prob_fraction <- function(num, den) {
  e <- gmp::sizeinbase(num, 2L) - gmp::sizeinbase(den, 2L)
  two <- gmp::as.bigz(2L)
  below <- num * two^pmax(-e, 0L) < den * two^pmax(e, 0L)
  shift <- pmin(1074L, 52L - e + as.integer(below))
  scaled <- num * two^shift
  whole <- scaled %/% den
  twice_rem <- 2L * (scaled %% den)
  up <- twice_rem > den | (twice_rem == den & whole %% 2L == 1L)
  as.numeric(whole + as.integer(up)) * 2^(-shift)
}

log_mass <- function(q) {
  if (q == 0L) return(-Inf)
  if (q == 1L) return(0)
  if (q > gmp::as.bigq(1, 2))
    return(as.numeric(log1p(-Rmpfr::mpfr(1L - q, 128L))))
  as.numeric(log(Rmpfr::mpfr(q, 128L)))
}
