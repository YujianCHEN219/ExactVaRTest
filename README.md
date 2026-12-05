
<!-- README.md is generated from README.Rmd. Please edit that file -->

# ExactVaRTest

**ExactVaRTest** backtests a sequence of one-step-ahead Value-at-Risk
forecasts. Supply the hits in time order, with 1 for an exception and 0
otherwise. `alpha` is the model’s exception probability. `sig` is the
level at which you test it.

| Test | What is tested | Exact reference distribution |
|----|----|----|
| Unconditional coverage (UC) | Does the hit count agree with the model rate? | Kupiec’s LR on all observations, with the hit count distributed as binomial under IID Bernoulli sampling at rate `alpha`. |
| Independence (IND) | Does the next hit depend on the previous hit? | Christoffersen’s first-order transition LR, calibrated over all orderings with the observed total number of hits. The common IID hit rate can be unknown. |
| Conditional coverage (CC) | Do the transitions agree with independent hits at the model rate? | Christoffersen’s conditional LR on all adjacent transitions. The observed first hit is fixed, and subsequent hits follow the IID Bernoulli model at rate `alpha`. |

## Installation

Published releases are available from
[CRAN](https://CRAN.R-project.org/package=ExactVaRTest). The examples
below use the development interface introduced after 0.1.3. To install
this source checkout with its tutorial, run the following command from
the package directory.

``` r
# install.packages("remotes")
remotes::install_local(".", build_vignettes = TRUE, dependencies = TRUE)
```

## Example

``` r
library(ExactVaRTest)

set.seed(42)
x <- rbinom(300, 1, 0.03)
result <- backtest_all(x, alpha = 0.05, sig = 0.05)
print(result, digits = 7)
#> Exact finite-sample backtests, n = 300 and model alpha = 0.05
#> Unconditional coverage
#>   LR = 5.552529, p = 0.02531681
#>   Decision at 0.05 = reject
#> Independence (given K = 7)
#>   LR = 0.3356486, p = 0.9591432
#>   Decision at 0.05 = fail to reject
#> Conditional coverage (given first hit = 0)
#>   LR = 5.83289, p = 0.04509756
#>   Decision at 0.05 = reject
```

There are seven exceptions, the first observation is 0, and none of the
seven exceptions is followed by another. At the 5% level, UC and CC
reject the model. IND finds little evidence of first-order dependence
given these seven exceptions. For a single test, use
`backtest_lr(x, alpha = 0.05, type = "cc")`.

## Working with exact probabilities

The sample backtests include every outcome tied with the observed
likelihood ratio in the right tail. They reject when the exact tail
probability is **strictly below** `sig`. The returned `reject` field
retains that decision even if the displayed p-value rounds to the
significance level. `log_pval` gives the natural logarithm when a small
positive p-value underflows in ordinary output.

Use `lr_ind_dist(n, k = ...)` to request the distribution for a
specified number of hits, and `lr_cc_dist(n, alpha, first = ...)` for a
specified initial hit. The corresponding `pval_lr_*` functions take a
**literal numeric LR cutoff**. Passing a rounded observed statistic can
move the cutoff across a probability atom. Use the original hit sequence
in `backtest_lr()` or `backtest_all()` for an observed sample.

The full CC distribution can use substantially more memory than a sample
backtest. On one macOS arm64 run with 300 observations, the highest
process memory across three trials was about 93 MiB for `backtest_all()`
on a seven-hit sample and 1,564 MiB for `lr_cc_dist()` with the first
hit fixed at 0. Both used `alpha = 0.05`. The tutorial gives the
likelihoods, conditional critical values and a rolling S&P 500 example.

``` r
vignette("ExactVaRTest-intro", package = "ExactVaRTest")
```

## References

- Kupiec, P. H. (1995). Techniques for verifying the accuracy of risk
  measurement models. *The Journal of Derivatives*, 3(2), 73–84.
  [Article](https://doi.org/10.3905/jod.1995.407942)
- Christoffersen, P. F. (1998). Evaluating interval forecasts.
  *International Economic Review*, 39(4), 841–862.
  [Article](https://doi.org/10.2307/2527341)

Related reading on exact inference for contingency tables includes
Mehta, Patel and Gray (1985), *Computing an exact confidence interval
for the common odds ratio in several 2 × 2 contingency tables*, Journal
of the American Statistical Association, 80(392), 969–973.

## Acknowledgements

I greatly appreciate Christian Francq, Christophe Hurlin, and
Jean-Michel Zakoïan’s guidance and support.

In particular, Christian Francq generously shared the initial idea.
Without his help, this package would not exist.

## License

GPL version 3 or later.
