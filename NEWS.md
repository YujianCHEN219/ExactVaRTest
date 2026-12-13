# ExactVaRTest 0.3.0

* `pval_lr_ind()` and `pval_lr_cc()` now validate `engine` even when the tail probability can be returned without running either engine.
* Backtests temporarily widen restrictive MPFR exponent limits and restore the caller's settings. LR statistics and log probabilities use adaptive precision when rounding to double precision is ambiguous.
* The independence and conditional coverage tests count ordered paths by forward dynamic programming in C++ or R. At each observation, the algorithm extends reachable paths and combines states using exact integer counts.
* For conditional coverage, likelihood bounds identify whole groups of paths inside or outside the right tail. A one-dimensional recursion counts groups included in full. These optimizations preserve the exact tail probability.
* The conditioning rules, inclusion of ties, rejection rule and public interfaces introduced or retained in 0.2.0 continue to apply.
* Likelihood statistics and log probabilities remain finite when intermediate integers exceed the default MPFR exponent range or their bit lengths exceed the R integer range. Probability rounding also handles these wide integers. For a uniquely maximal all-rare path, a likelihood bound gives the exact tail directly.

# ExactVaRTest 0.2.0

* The independence test (IND) uses Christoffersen's transition statistic and conditions on the observed number of exceptions. Its finite-sample p-value is valid under an IID Bernoulli null with an unknown common rate.
* Conditional coverage (CC) uses the likelihood of the n − 1 transitions given the first hit. Its coverage component uses the subsequent n − 1 observations. The CC reference distribution fixes the observed first hit. Standalone Kupiec UC continues to use all n observations.
* Both sample backtest functions include all tied likelihood ratios in the right tail and compare the exact probability to the supplied significance level using a strict inequality. Results include `log_pval` and calibration status. This fixes previous discrepancies between individual and combined tests.
* When migrating from 0.1.3, supply `k = sum(x)` to the low-level IND distribution and p-value functions and `first = x[1L]` to the CC functions. The sample backtests derive both values from `x`. A numeric cutoff passed to a low-level p-value function is interpreted literally.
* Exact path counts replace probability pruning. The default `prune_threshold` is zero. Positive legacy values issue a warning and use the full distribution. The package now uses `gmp` and `Rmpfr` and requires R 3.6.0 or later.
* Updated the conditional critical values and rolling backtests. Each S&P 500 forecast now uses the preceding 250 returns. The documentation focuses on VaR backtesting.

# ExactVaRTest 0.1.3

* Documentation-only changes to address CRAN review:
  - Added single quotes for software/package names in Title/Description.
  - Added auto-linking references (DOIs) in Description.
  - Added \value to exported functions/methods and clarified @return.
  - No functional changes.

# ExactVaRTest 0.1.2 (not on CRAN)

* Repo made public and URLs fixed.
* Removed bundled GPL-3 text and "+ file LICENSE".

# ExactVaRTest 0.1.1

* Initial CRAN submission.
