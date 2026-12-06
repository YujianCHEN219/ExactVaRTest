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

# Take log(num/den), or log1p(sign * num/den) for an exact excess or
# deficit from one. The usual conversion is safe if both integers and
# their quotient fit inside MPFR's exponent range.
fraction_log <- function(num, den, bits, sign = 0L) {
  sizes_num <- as.double(gmp::sizeinbase(num, 2L))
  sizes_den <- as.double(gmp::sizeinbase(den, 2L))
  range <- Rmpfr::.mpfr_erange()
  limit <- min(-as.double(range[1L]), as.double(range[2L])) - 2
  if (max(sizes_num, sizes_den) <= limit) {
    value <- Rmpfr::mpfr(num, bits) / Rmpfr::mpfr(den, bits)
  } else {
    # Truncate only below four guard bits; each nonzero mantissa is in
    # [1/2, 1] after rounding. Keep the binary exponents outside MPFR.
    mantissa <- function(x, widths) {
      drop <- pmax(widths - bits - 4, 0)
      top <- x %/% (gmp::as.bigz(2L)^drop)
      Rmpfr::ldexpMpfr(Rmpfr::mpfr(top, bits), drop - widths)
    }
    value <- mantissa(num, sizes_num) / mantissa(den, sizes_den)
    exponent <- sizes_num - sizes_den
    if (sign == 0L)
      return(log(value) + exponent * log(Rmpfr::mpfr(2L, bits)))
    value <- Rmpfr::ldexpMpfr(value, exponent)
  }
  if (sign == 0L) log(value) else log1p(sign * value)
}

wide_lr <- function(ratio, bits = 128L) {
  num <- gmp::numerator(ratio)
  den <- gmp::denominator(ratio)
  near <- ratio <= 2L
  out <- Rmpfr::mpfr(rep(0, length(ratio)), bits)
  if (any(near))
    out[near] <- fraction_log(num[near] - den[near], den[near], bits, 1L)
  if (any(!near))
    out[!near] <- fraction_log(num[!near], den[!near], bits)
  2L * out
}

# A positive logarithm of a rational cannot equal a positive binary
# rational. Increase precision until the rounded interval excludes cutoff.
# Mantissa truncation, conversion and division each cost at most one unit
# roundoff. Away from one the two normalized log terms may have opposite
# signs, but |log(ratio)| >= log(2). The bound includes their addition.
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
  # Even the upper bound 2^(e+1) is below the halfway point to the
  # smallest subnormal. This also avoids a giant power for tiny masses.
  if (all(e < -1075)) return(numeric(length(e)))
  two <- gmp::as.bigz(2L)
  below <- num * two^pmax(-e, 0L) < den * two^pmax(e, 0L)
  shift <- pmin(1074L, 52L - e + as.integer(below))
  scaled <- num * two^shift
  whole <- scaled %/% den
  twice_rem <- 2L * (scaled %% den)
  up <- twice_rem > den | (twice_rem == den & whole %% 2L == 1L)
  as.numeric(whole + as.integer(up)) * 2^(-shift)
}

# A distribution shares one denominator across all atoms.
log_probabilities <- function(num, den) {
  out <- as.numeric(fraction_log(num, den, 128L))
  near <- which(2L * num > den)
  if (length(near)) {
    out[near] <- as.numeric(fraction_log(den - num[near], den, 128L, -1L))
    out[num == den] <- 0
  }
  out
}

log_mass <- function(q) {
  log_probabilities(gmp::numerator(q), gmp::denominator(q))
}
