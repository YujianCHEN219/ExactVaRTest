#' Exact finite-sample distributions of VaR likelihood-ratio statistics
#'
#' UC uses all n observations and returns one entry for each hit count from
#' zero to n. IND conditions on the observed total number of hits under IID
#' Bernoulli sampling with unknown common rate. CC uses the transition
#' likelihood and conditions on the observed first hit under the model rate.
#' Its UC fields always contain the separate, full-sample binomial distribution.
#' @param n Positive integer sample size.
#' @param alpha Model exception probability strictly between 0 and 1, interpreted
#'   as its supplied binary numeric value. IND accepts it for compatibility.
#' @param prune_threshold Deprecated. Positive thresholds generate a warning.
#'   All exact computations retain the full probability mass.
#' @param ... Unused. Supply conditioning and engine arguments by name.
#' @param k Observed total number of hits, required for IND.
#' @param first Observed first hit, required for CC.
#' @param engine Forward dynamic programming engine. Choose automatic selection,
#'   compiled C++, or R. Both engines count paths with exact integers.
#' @return UC and IND return LR, prob and log_prob. CC returns these fields
#'   suffixed with _cc and _uc. A positive mass below the double range can
#'   be recovered on the log scale. Distinct LR values can display identically
#'   after rounding. lr_uc_dist() preserves hit-count order. The conditional
#' distribution functions return atoms aggregated and ordered by LR,
#' including the standalone UC law returned in the CC result.
#' @details Use `k = sum(x)` for the IND law and `first = x[1L]` for
#'   the CC law of an observed binary sample. Both distributions include
#'   all reachable outcomes. A sum of exported double-precision masses can
#'   differ slightly from one through rounding. The sample backtests sum the
#'   exact right-tail mass before converting it for display.
#'
#'   Constructing a full CC distribution can use substantially more memory
#'   than testing one sample. See the package vignette for measured examples.
#' @seealso [backtest_lr()], [pval_lr_uc()]
#' @examples
#' lr_uc_dist(8, 0.05)
#' lr_ind_dist(8, k = 2)
#' lr_cc_dist(8, 0.05, first = 0)
#' @export
lr_uc_dist <- function(n, alpha = 0.05) {
  n <- check_size(n)
  check_alpha(alpha)
  with_working_range(exact_distribution("uc", n, alpha))
}

#' @rdname lr_uc_dist
#' @export
lr_ind_dist <- function(n, alpha = 0.05, prune_threshold = 0, ..., k = NULL,
                        engine = c("auto", "cpp", "R")) {
  if (...length()) stop("Supply k and engine by name.")
  n <- check_size(n)
  check_alpha(alpha)
  check_prune(prune_threshold)
  check_condition("ind", n, k, NULL)
  engine <- match.arg(engine)
  with_working_range(exact_distribution("ind", n, alpha, k = k, engine = engine))
}

#' @rdname lr_uc_dist
#' @export
lr_cc_dist <- function(n, alpha = 0.05, prune_threshold = 0, ..., first = NULL,
                       engine = c("auto", "cpp", "R")) {
  if (...length()) stop("Supply first and engine by name.")
  n <- check_size(n)
  check_alpha(alpha)
  check_prune(prune_threshold)
  check_condition("cc", n, NULL, first)
  engine <- match.arg(engine)
  with_working_range({
    cc <- exact_distribution("cc", n, alpha, first = first, engine = engine)
    uc <- exact_distribution("uc", n, alpha, aggregate_uc = TRUE)
    list(LR_cc = cc$LR, prob_cc = cc$prob, LR_uc = uc$LR, prob_uc = uc$prob,
         log_prob_cc = cc$log_prob, log_prob_uc = uc$log_prob)
  })
}

observed_stat <- function(x, alpha, type) {
  s <- sample_counts(x)
  check_alpha(alpha)
  with_working_range({
    lp <- sample_endpoint(s, alpha, type)
    if (is.null(lp)) rounded_lr(observed_ratio(s, alpha, type)) else -2 * lp
  })
}

#' Kupiec and Christoffersen likelihood-ratio statistics
#' @param x Nonempty ordered vector of binary exception indicators.
#' @inheritParams lr_uc_dist
#' @return Numeric LR statistic. UC uses the whole sample. IND and CC use
#'   all adjacent transitions, conditional on the initial observation.
#' @details If \eqn{K} is the total number of hits, the coverage component
#'   of CC uses \eqn{K-I_1} hits in \eqn{n-1} successor positions.
#'   Standalone UC uses \eqn{K} hits in all \eqn{n} observations.
#'   With one observation, both transition statistics are zero.
#' @seealso [backtest_lr()]
#' @export
lr_uc_stat <- function(x, alpha = 0.05) observed_stat(x, alpha, "uc")

#' @rdname lr_uc_stat
#' @export
lr_ind_stat <- function(x, alpha = 0.05) observed_stat(x, alpha, "ind")

#' @rdname lr_uc_stat
#' @export
lr_cc_stat <- function(x, alpha = 0.05) observed_stat(x, alpha, "cc")

literal_tail <- function(type, lr_obs, n, alpha, k, first, log.p, engine) {
  n <- check_size(n)
  check_alpha(alpha)
  check_condition(type, n, k, first)
  if (!scalar_number(lr_obs)) stop("lr_obs must be one numeric cutoff.")
  if (!is.logical(log.p) || length(log.p) != 1L || is.na(log.p))
    stop("log.p must be TRUE or FALSE.")
  if (lr_obs <= 0) return(if (log.p) 0 else 1)
  if (lr_obs == Inf || (type != "uc" && n == 1L) ||
      (type == "ind" && k %in% c(0L, n))) return(if (log.p) -Inf else 0)
  with_working_range({
    lp <- if (type != "ind")
      endpoint_log_mass(n - as.integer(type == "cc"), alpha, cutoff = lr_obs)
    if (is.null(lp)) {
      ctx <- score_context(n, if (type == "ind") 0.5 else alpha)
      q <- tail_mass(type, ctx, k, first, NULL, lr_obs, engine)
      if (log.p) log_mass(q) else prob_double(q)
    } else if (log.p) lp else 0
  })
}

#' Inclusive right-tail probability at a numerical LR cutoff
#' @inheritParams lr_uc_dist
#' @param lr_obs Literal numeric LR cutoff, possibly infinite. Rounding an
#'   observed statistic to a scalar can move it across a probability atom.
#'   Use backtest_lr() on the observations for an exact observation-based tail.
#' @param log.p Logical. Return the natural logarithm of the probability.
#' @return Probability of an LR at least as large as the supplied cutoff, or
#'   its natural logarithm if requested. A cutoff above all possible LR
#'   values gives probability zero and log probability `-Inf`.
#' @seealso [backtest_lr()], [lr_uc_dist()]
#' @examples
#' pval_lr_ind(2, n = 4, k = 2)
#' pval_lr_cc(2, n = 4, alpha = 0.25, first = 0)
#' @export
pval_lr_uc <- function(lr_obs, n, alpha = 0.05, log.p = FALSE) {
  literal_tail("uc", lr_obs, n, alpha, NULL, NULL, log.p, "auto")
}

#' @rdname pval_lr_uc
#' @export
pval_lr_ind <- function(lr_obs, n, alpha = 0.05, prune_threshold = 0, ..., k = NULL,
                        log.p = FALSE, engine = c("auto", "cpp", "R")) {
  if (...length()) stop("Supply k, log.p and engine by name.")
  check_prune(prune_threshold)
  engine <- match.arg(engine)
  literal_tail("ind", lr_obs, n, alpha, k, NULL, log.p, engine)
}

#' @rdname pval_lr_uc
#' @export
pval_lr_cc <- function(lr_obs, n, alpha = 0.05, prune_threshold = 0, ..., first = NULL,
                       log.p = FALSE, engine = c("auto", "cpp", "R")) {
  if (...length()) stop("Supply first, log.p and engine by name.")
  check_prune(prune_threshold)
  engine <- match.arg(engine)
  literal_tail("cc", lr_obs, n, alpha, NULL, first, log.p, engine)
}

#' Exact finite-sample VaR backtests
#' @inheritParams lr_uc_stat
#' @inheritParams lr_uc_dist
#' @param type One of "uc", "ind" or "cc".
#' @param sig Significance level between zero and one, inclusive. Reject when the exact p-value is
#'   strictly smaller than the supplied level.
#' @return backtest_lr() returns an ExactVaRBacktest with stat, pval, log_pval,
#'   reject, type, alpha, sig, n, k and first. backtest_all() returns an
#'   ExactVaRBacktestAll with a result for each test and shared sample metadata.
#'   A calibration failure warns and gives the affected test status
#'   `unavailable`, a diagnostic message, and missing probability and decision.
#'   Successful calibrations have status `ok`. The two sample backtest
#'   functions give the same result for a given test.
#' @details The exact tail includes outcomes tied with the observed likelihood
#'   ratio. IND conditions on the full-sample hit count and CC conditions on
#'   the observed first hit. Use `reject` for the decision near a significance
#'   boundary and `log_pval` for positive probabilities below the double range.
#' @seealso [lr_uc_dist()], [lr_uc_stat()], [pval_lr_uc()]
#' @examples
#' x <- c(0, 1, 0, 1)
#' backtest_lr(x, type = "ind")
#' backtest_all(x, alpha = 0.25)
#' @export
backtest_lr <- function(x, alpha = 0.05, type = c("uc", "ind", "cc"), sig = 0.05,
                        prune_threshold = 0) {
  type <- match.arg(type)
  s <- sample_counts(x)
  check_alpha(alpha)
  check_sig(sig)
  check_prune(prune_threshold)
  result <- with_working_range(sample_result(s, alpha, type, sig))
  structure(c(result[c("stat", "pval", "reject")],
              list(type = type, alpha = alpha, sig = sig, n = s$n),
              result[setdiff(names(result), c("stat", "pval", "reject"))],
              s[c("k", "first")]), class = "ExactVaRBacktest")
}

#' @rdname backtest_lr
#' @export
backtest_all <- function(x, alpha = 0.05, sig = 0.05, prune_threshold = 0) {
  s <- sample_counts(x)
  check_alpha(alpha)
  check_sig(sig)
  check_prune(prune_threshold)
  tests <- with_working_range(lapply(c("uc", "ind", "cc"),
    function(type) sample_result(s, alpha, type, sig)))
  names(tests) <- c("uc", "ind", "cc")
  structure(c(tests, list(sig = sig, alpha = alpha), s[c("n", "k", "first")]),
            class = "ExactVaRBacktestAll")
}

print_result <- function(x, type, sig, digits, k, first) {
  title <- switch(type, uc = "Unconditional coverage", ind = "Independence",
                  cc = "Conditional coverage")
  if (type == "ind" && length(k)) title <- paste0(title, " (given K = ", k, ")")
  if (type == "cc" && length(first)) title <- paste0(title, " (given first observation = ", first, ")")
  show_num <- function(v) format(v, digits = digits, trim = TRUE)
  p <- show_num(x$pval)
  if (isTRUE(x$pval == 0) && length(x$log_pval) && is.finite(x$log_pval))
    p <- paste0("below double range (log p = ", show_num(x$log_pval), ")")
  decision <- if (isTRUE(x$reject)) "reject" else if (identical(x$reject, FALSE))
    "fail to reject" else "unavailable"
  cat(title, "\n", "  LR = ", show_num(x$stat), ", p = ", p, "\n",
      "  Decision at ", show_num(sig), " = ", decision, "\n", sep = "")
  if (!is.null(x$message)) cat("  ", x$message, "\n", sep = "")
}

#' Print an exact finite-sample backtest
#' @param x An object of class `ExactVaRBacktest` or `ExactVaRBacktestAll`.
#' @param digits Number of significant digits for display.
#' @param ... Additional arguments, ignored.
#' @return The input object `x`, returned invisibly with its original class.
#'   The method prints the likelihood-ratio statistic, exact p-value, and
#'   decision for each test in `x`.
#' @export
print.ExactVaRBacktest <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("Exact finite-sample backtest, n =", x$n)
  if (x$type != "ind") cat(" and model alpha =", format(x$alpha))
  cat("\n")
  print_result(x, x$type, x$sig, digits, x$k, x$first)
  invisible(x)
}

#' @rdname print.ExactVaRBacktest
#' @export
print.ExactVaRBacktestAll <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("Exact finite-sample backtests, n =", x$n, "and model alpha =", format(x$alpha), "\n")
  for (type in c("uc", "ind", "cc")) print_result(x[[type]], type, x$sig, digits, x$k, x$first)
  invisible(x)
}
