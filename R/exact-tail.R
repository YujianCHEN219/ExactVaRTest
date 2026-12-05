bernoulli_mass <- function(a, m, h, multiplicity) {
  if (!length(h)) return(gmp::as.bigq(0L))
  den <- gmp::denominator(a)
  num <- gmp::numerator(a)
  weights <- num^h * (den - num)^(m - h)
  gmp::as.bigq(sum(multiplicity * weights), den^m)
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
    tab <- run_tables(n, k, 0:1, engine)
    keep <- select_tail(type, ctx, m, tab[, 2L] + tab[, 4L], tab, target, threshold)
    count <- if (any(keep)) sum(path_counts(tab[keep, , drop = FALSE], n, engine)) else 0L
    return(gmp::as.bigq(count, gmp::chooseZ(n, k)))
  }
  # The fitted Markov model contains the common-rate model. Therefore all
  # paths with a given suffix count enter if its UC component clears the cutoff.
  h <- 0:m
  certain <- rough_lr("uc", ctx, m, h) > threshold + ctx$error
  # The fitted likelihood is at most one, giving an upper bound as well.
  maximum <- -2 * (h * ctx$la + (m - h) * ctx$lb)
  unresolved <- !certain & maximum >= threshold - ctx$error
  counts <- gmp::as.bigz(integer(length(h)))
  if (any(certain)) counts[certain] <- gmp::chooseZ(m, h[certain])
  if (any(unresolved)) {
    tab <- run_tables(n, h[unresolved] + first, first, engine)
    suffix <- tab[, 5L] - first
    keep <- select_tail(type, ctx, m, suffix, tab, target, threshold)
    if (any(keep)) {
      paths <- path_counts(tab[keep, , drop = FALSE], n, engine)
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
