#' Exact finite-sample VaR backtesting
#'
#' Forward dynamic programming counts ordered binary paths for the conditional
#' IND and CC laws. Standalone UC uses the full-sample binomial law.
#' @details Start with [backtest_all()] for an ordered exception series.
#'   Under the IND null, all orders of the observed hits are equally likely.
#'   Under the CC null, the observed first hit is fixed and the successors
#'   are IID Bernoulli at the model rate. The tutorial includes conditional
#'   critical values and a one-step-ahead S&P 500 example.
#' @references
#' Kupiec (1995), \doi{10.3905/jod.1995.407942}.
#' Christoffersen (1998), \doi{10.2307/2527341}.
#' @importFrom Rcpp sourceCpp
#' @useDynLib ExactVaRTest, .registration = TRUE
"_PACKAGE"
