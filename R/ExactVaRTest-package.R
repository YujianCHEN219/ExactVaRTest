#' Exact finite-sample VaR backtesting
#'
#' Run counts enumerate the ordered binary paths for the conditional IND and
#' CC laws. Standalone UC uses the full-sample binomial law.
#' @importFrom Rcpp sourceCpp
#' @useDynLib ExactVaRTest, .registration = TRUE
"_PACKAGE"
