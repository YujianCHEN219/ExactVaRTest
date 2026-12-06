
<!-- README.md is generated from README.Rmd. Please edit that file -->

# ExactVaRTest

Fast exact finite-sample backtesting for Value-at-Risk (VaR) models in
R.

**ExactVaRTest** uses forward dynamic programming to compute exact
finite-sample distributions and p-values for Christoffersen’s (1998)
independence (IND) and conditional coverage (CC) VaR backtests. The IND
test conditions on the observed number of exceptions, and the CC test
conditions on whether the first observation is an exception. The package
also provides Kupiec’s (1995) unconditional coverage (UC) test using the
binomial distribution for the full sample.

These exact p-values are particularly useful in small samples or at very
low exception rates, where the usual asymptotic $\chi^2$ approximation
can lead to size distortions.

- `backtest_lr()` returns the likelihood-ratio statistic, exact p-value,
  and test decision for one selected test (UC, IND, or CC).

- `backtest_all()` returns separate results for UC, IND, and CC in one
  call.

## Installation

### CRAN

``` r
install.packages("ExactVaRTest")
```

[CRAN package page](https://CRAN.R-project.org/package=ExactVaRTest) ·
[Package DOI](https://doi.org/10.32614/CRAN.package.ExactVaRTest)

### GitHub (development)

``` r
# install.packages("pak")
pak::pak("YujianCHEN219/ExactVaRTest")
```

## Example

``` r
library(ExactVaRTest)

alpha <- 0.01  # Target exception rate for one-day 99% VaR

# Simulate 250 trading days (1 = VaR exception, 0 = no exception).
set.seed(42)
x <- rbinom(250, size = 1, prob = alpha)

# Test conditional coverage.
bt <- backtest_lr(x, alpha = alpha, type = "cc")
print(bt)
#> Exact finite-sample backtest, n = 250 and model alpha = 0.01
#> Conditional coverage (given first observation = 0)
#>   LR = 1.172, p = 0.407
#>   Decision at 0.05 = fail to reject
```

## Main features

- Backtests on a single series with few VaR exceptions typically run in
  seconds or less.
- Exact right-tail p-values include outcomes tied with the observed test
  statistic.
- The forward algorithm runs in C++ via `Rcpp`, with an automatic R
  fallback. The package uses `gmp` for exact integer and rational
  arithmetic and `Rmpfr` for high-precision calculations.

## Suggested readings

1.  Christoffersen, P. F. (1998). *Evaluating interval forecasts.*
    International Economic Review, 39(4), 841–862.

2.  Kupiec, P. H. (1995). *Techniques for verifying the accuracy of risk
    measurement models.* The Journal of Derivatives, 3(2), 73–84.

3.  Mehta, C. R., Patel, N. R., & Gray, R. (1985). *Computing an exact
    confidence interval for the common odds ratio in several 2 × 2
    contingency tables.* Journal of the American Statistical
    Association, 80(392), 969–973.

## Acknowledgements

I greatly appreciate Christian Francq, Christophe Hurlin, and
Jean-Michel Zakoïan’s guidance and support.

In particular, Christian Francq generously shared the initial idea.
Without his help, this package would not exist.

## License

This package is licensed under the GNU General Public License, version 3
or later.
