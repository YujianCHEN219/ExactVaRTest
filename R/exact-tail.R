# For m >= 1075 and r < 1/2, the unique all-rare path has positive mass
# r^m strictly below half the smallest binary64 subnormal. Its fitted UC
# or Markov likelihood is one, even when the fixed first observation is
# the opposite bit. Every other path has null mass >= r^(m-1)*(1-r)
# and fitted likelihood <= 1. Use that upper LR bound for numeric cutoffs.
endpoint_log_mass <- function(m, alpha, hits = NULL, cutoff = NULL) {
  if (m < 1075L || alpha == 0.5) return(NULL)
  r <- min(alpha, 1 - alpha)
  if (!is.null(hits) && hits != if (alpha < 0.5) m else 0L) return(NULL)
  # This cheap screen only chooses whether to try the certified bound.
  if (!is.null(cutoff) && cutoff < -m * log(r)) return(NULL)
  bits <- 128L
  repeat {
    rare <- Rmpfr::mpfr(r, bits)
    lr <- log(rare)
    lp <- m * lr
    # MPFR rounds each elementary operation to nearest. The log terms
    # have the same sign, so 16 unit roundoffs cover both expressions.
    tol <- Rmpfr::mpfr(2L, bits)^(4L - bits)
    if (!is.null(cutoff)) {
      upper <- -2L * ((m - 1L) * lr + log1p(-rare))
      if (cutoff <= upper + abs(upper) * tol) return(NULL)
      maximum <- -2L * lp
      radius <- maximum * tol
      if (cutoff > maximum + radius) return(-Inf)
      included <- cutoff < maximum - radius
    } else included <- TRUE
    radius <- abs(lp) * tol
    lower <- as.numeric(lp - radius)
    if (included && identical(lower, as.numeric(lp + radius))) return(lower)
    if (bits > .Machine$integer.max %/% 2L)
      stop("Required endpoint precision exceeds the MPFR interface.")
    bits <- 2L * bits
  }
}

sample_endpoint <- function(s, alpha, type) {
  if (type == "ind") return(NULL)
  if (type == "uc") return(endpoint_log_mass(s$n, alpha, hits = s$k))
  endpoint_log_mass(s$n - 1L, alpha, hits = s$k - s$first)
}

# Every R model rate is dyadic. Its exact denominator after m trials
# has m*log2(d)+1 bits. Each weight, partial sum and atom fits that width.
# gmp stores the total byte length of a bigz vector in a signed R integer.
# Allow space for limb rounding, headers and the binary64 midpoint test.
mass_chunk_size <- function(d, m) {
  width <- as.double(m) * (gmp::sizeinbase(d, 2L) - 1L) + 1
  bytes <- 8 + 4 * ceiling((width + 1076) / 32)
  if (bytes + 4 > .Machine$integer.max)
    stop("One exact probability exceeds the gmp byte-vector interface.")
  max(1, floor((64 * 1024^2 - 4) / bytes))
}

bernoulli_mass <- function(a, m, h, multiplicity) {
  if (!length(h)) return(gmp::as.bigq(0L))
  den <- gmp::denominator(a)
  num <- gmp::numerator(a)
  size <- mass_chunk_size(den, m)
  total <- gmp::as.bigz(0L)
  for (start in seq(1, length(h), by = size)) {
    i <- seq(start, min(start + size - 1, length(h)))
    weight <- num^h[i] * (den - num)^(m - h[i])
    total <- total + sum(multiplicity[i] * weight)
  }
  gmp::as.bigq(total, den^m)
}

tail_mass <- function(type, ctx, k, first, target, threshold, engine) {
  if (threshold == Inf) return(gmp::as.bigq(0L))
  if (threshold <= 0 && (is.null(target) || target == 1L)) return(gmp::as.bigq(1L))
  n <- ctx$n
  if (type == "uc") {
    h <- 0:n
    keep <- select_tail(type, ctx, n, h, NULL, target, threshold)
    return(bernoulli_mass(ctx$a, n, h[keep], gmp::chooseZ(n, h[keep])))
  }
  m <- n - 1L
  if (type == "ind") {
    state <- dp_tables(n, k, 0:1, engine)
    tab <- state$tab
    keep <- select_tail(type, ctx, m, tab[, 2L] + tab[, 4L], tab, target, threshold)
    count <- if (any(keep)) sum(state$paths[keep]) else 0L
    return(gmp::as.bigq(count, sum(state$paths)))
  }
  # The fitted Markov model contains the common-rate model. Therefore all
  # paths with a given suffix count enter if its UC component clears the cutoff.
  h <- 0:m
  certain <- rough_lr("uc", ctx, m, h) > threshold + ctx$error
  # The fitted likelihood is at most one, giving an upper bound as well.
  maximum <- -2 * (h * ctx$la + (m - h) * ctx$lb)
  unresolved <- !certain & maximum >= threshold - ctx$error
  counts <- gmp::as.bigz(integer(length(h)))
  if (any(certain)) counts[certain] <- hit_marginal(m, engine)[h[certain]+1L]
  if (any(unresolved)) {
    state <- dp_tables(n, h[unresolved] + first, first, engine)
    tab <- state$tab
    suffix <- tab[, 2L] + tab[, 4L]
    keep <- select_tail(type, ctx, m, suffix, tab, target, threshold)
    if (any(keep)) {
      paths <- state$paths[keep]
      groups <- split(seq_along(paths), suffix[keep])
      totals <- lapply(groups, function(i) sum(paths[i]))
      counts[as.integer(names(groups)) + 1L] <- do.call(c, unname(totals))
    }
  }
  active <- counts > 0L
  bernoulli_mass(ctx$a, m, h[active], counts[active])
}

# Cache only small-sample results, bounded independently of session length.
# The hexadecimal representation preserves every bit of the model parameter.
small_cache <- new.env(parent = emptyenv())
small_cache$entries <- 0L

sample_result <- function(s, alpha, type, sig, engine = "auto") {
  lp <- sample_endpoint(s, alpha, type)
  if (!is.null(lp))
    return(list(stat = -2 * lp, pval = 0, reject = sig > 0, log_pval = lp, status = "ok"))
  cached <- s$n <= 12L && engine == "auto"
  if (cached) {
    key <- paste(c(type, s$n, if (type != "ind") sprintf("%a", alpha),
                   if (type != "uc") s$table, if (type != "cc") s$k,
                   if (type == "cc") s$first), collapse = "/")
    value <- small_cache[[key]]
  } else value <- NULL
  if (is.null(value)) {
    ratio <- observed_ratio(s, alpha, type)
    stat <- as.numeric(wide_lr(ratio))
    mass <- tryCatch({
      q <- if (ratio == 1L) gmp::as.bigq(1L) else {
        ctx <- score_context(s$n, if (type == "ind") 0.5 else alpha)
        tail_mass(type, ctx, s$k, s$first, ratio, stat, engine)
      }
      if (length(q) != 1L || is.na(q) || q <= 0L || q > 1L)
        stop("The observed path must have strictly positive right-tail mass at most one.")
      q
    }, error = identity)
    if (inherits(mass, "error")) {
      reason <- conditionMessage(mass)
      warning(toupper(type), " calibration unavailable: ", reason, call. = FALSE)
      return(list(stat = stat, pval = NA_real_, reject = NA, log_pval = NA_real_,
                  status = "unavailable", message = reason))
    }
    value <- list(stat = stat, pval = prob_double(mass), log_pval = log_mass(mass),
                  mass = mass)
    if (cached) {
      if (small_cache$entries >= 4096L) {
        rm(list = ls(small_cache), envir = small_cache)
        small_cache$entries <- 0L
      }
      small_cache[[key]] <- value
      small_cache$entries <- small_cache$entries + 1L
    }
  }
  list(stat = value$stat, pval = value$pval,
       reject = as.logical(value$mass < gmp::as.bigq(sig)),
       log_pval = value$log_pval, status = "ok")
}
