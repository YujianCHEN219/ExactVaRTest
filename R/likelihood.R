# Rmpfr's exponent limits belong to the calling thread. Widen only a
# restrictive bound, and restore it on every exit, including an error.
with_working_range <- function(code) {
  previous <- Rmpfr::.mpfr_erange()
  standard <- c(Emin = -1073741823L, Emax = 1073741823L)
  change <- c(previous[[1L]] > standard[[1L]], previous[[2L]] < standard[[2L]])
  if (any(change)) {
    kinds <- names(standard)[change]
    on.exit(Rmpfr::.mpfr_erange_set(kinds, previous[change]))
    if (!all(Rmpfr::.mpfr_erange_set(kinds, standard[change])))
      stop("Could not establish the working MPFR exponent range.")
  }
  force(code)
}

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

# Extract the leading bits without passing the width of an unbounded
# integer to an R integer API. Each exact block division discards only
# digits below the requested prefix. The offset is exact in binary64:
# for the supported n, even 1074*n plus the fitted-count powers is < 2^53.
integer_mantissa <- function(x, bits, block_bits = 2^28) {
  two <- gmp::as.bigz(2L)
  keep <- as.double(bits) + 4
  offset <- numeric(length(x))
  if (any(x >= two^min(block_bits, 2^20))) {
    block <- two^block_bits
    threshold <- block * two^keep
    repeat {
      trim <- x >= threshold
      if (!any(trim)) break
      if (all(trim)) x <- x %/% block else x[trim] <- x[trim] %/% block
      offset[trim] <- offset[trim] + block_bits
    }
  }
  # The remaining width is at most block_bits + keep.
  width <- as.double(gmp::sizeinbase(x, 2L))
  drop <- pmax(width - keep, 0)
  top <- x %/% (two^drop)
  # Parsing the binary fraction also works when bits exceeds MPFR's
  # active exponent ceiling. No large exponent is converted to int.
  value <- Rmpfr::mpfr(paste0("0.", as.character(top, b = 2L)), bits, base = 2L)
  list(value = value, exponent = offset + width)
}

# log(num/den), or log1p(sign * num/den) for a difference from one.
fraction_log <- function(num, den, bits, sign = 0L) {
  range <- Rmpfr::.mpfr_erange()
  limit <- min(16384, -as.double(range[1L]) - 2, as.double(range[2L]) - 2)
  bound <- gmp::as.bigz(2L)^max(limit, 0)
  if (all(num < bound) && all(den < bound)) {
    value <- Rmpfr::mpfr(num, bits) / Rmpfr::mpfr(den, bits)
  } else {
    a <- integer_mantissa(num, bits)
    b <- integer_mantissa(den, bits)
    value <- a$value / b$value
    exponent <- a$exponent - b$exponent
    two <- Rmpfr::mpfr(2L, bits)
    if (sign == 0L) return(log(value) + exponent * log(two))
    value <- value * two^Rmpfr::mpfr(exponent, bits)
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

# For log(x) away from one, the normalized logarithms have total
# magnitude at most 3*abs(log(x)) when x >= 2 or x <= 1/2. For
# log1p(x) and log1p(-x) below, the relative condition number is <= 2.
# The mantissa truncation, nearest rounding, division and log operations
# in fraction_log are covered by 64 units of relative roundoff, including
# the final enclosure arithmetic. Compare rounded endpoints and refine
# only unresolved entries. A nonzero log of a rational cannot equal a
# binary rounding midpoint; exact zeros are handled directly.
rounded_logs <- function(n, evaluate) {
  active <- seq_len(n)
  out <- numeric(n)
  bits <- 128L
  while (length(active)) {
    value <- evaluate(active, bits)
    tol <- Rmpfr::mpfr(2L, bits)^(6L - bits)
    a <- as.numeric(value * (1L - tol))
    b <- as.numeric(value * (1L + tol))
    out[active] <- a
    active <- active[a != b]
    if (length(active)) bits <- more_precision(bits)
  }
  out
}

more_precision <- function(bits) {
  if (bits > .Machine$integer.max %/% 2L)
    stop("Required precision exceeds the MPFR interface.")
  2L * bits
}

rounded_lr <- function(ratio) {
  rounded_logs(length(ratio), function(i, bits) wide_lr(ratio[i], bits))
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
    bits <- more_precision(bits)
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
  # First locate the binary64 binade in units of its smallest subnormal.
  # Since 0 <= num/den <= 1, units has at most 1075 bits, independently
  # of the representation of the original numerator and denominator.
  two <- gmp::as.bigz(2L)
  units <- (num * two^1074L) %/% den
  drop <- pmax(gmp::sizeinbase(units, 2L) - 53L, 0L)
  whole <- units %/% (two^drop)
  shift <- 1074L - drop
  # Compare the exact rational to the midpoint, including halfway to zero.
  scaled <- num * two^(shift + 1L)
  midpoint <- (2L * whole + 1L) * den
  up <- scaled > midpoint | (scaled == midpoint & whole %% 2L == 1L)
  as.numeric(whole + as.integer(up)) * 2^(-shift)
}

# A distribution shares one denominator across all atoms.
log_probabilities <- function(num, den) {
  out <- numeric(length(num))
  out[num == 0L] <- -Inf
  den_at <- function(i) if (length(den) == 1L) den else den[i]
  far <- which(num > 0L & 2L * num <= den)
  if (length(far)) {
    out[far] <- rounded_logs(length(far), function(i, bits) {
      j <- far[i]
      fraction_log(num[j], den_at(j), bits)
    })
  }
  near <- which(2L * num > den & num < den)
  if (length(near)) {
    deficit <- den_at(near) - num[near]
    out[near] <- rounded_logs(length(near), function(i, bits)
      fraction_log(deficit[i], den_at(near[i]), bits, -1L))
  }
  out
}

log_mass <- function(q) {
  log_probabilities(gmp::numerator(q), gmp::denominator(q))
}
