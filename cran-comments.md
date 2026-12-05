# ExactVaRTest 0.2.0

## Changes since 0.1.3

The independence test now conditions on the observed number of exceptions. The conditional coverage test uses the likelihood of the transitions given the first observation and calibrates its finite-sample distribution at that initial observation. The two high-level interfaces agree on right-tail ties and rejection decisions. NEWS describes the migration of the low-level interfaces.

## Candidate and checks

The candidate was built with R 4.6.2 on Ubuntu. All checks use the same source archive, with SHA-256 `21aa926e37c81bf54c0351c18764a472d9de5ed740415d83682782b533a7adef`.

Every environment reported `Status: OK` for `R CMD check --as-cran` (0 errors, 0 warnings, 0 notes). The checks included examples, vignette rebuilding and the PDF and HTML manuals. All 126 package assertions also passed without skips after installation from the archive.

| Environment | R versions checked |
|---|---|
| Ubuntu 26.04.1 LTS x86_64 | R 4.6.2 and R-devel r91029 |
| Windows Server x64 | R 4.6.2 and R-devel r90926 |
| macOS 26.7.2 arm64 | R 4.6.2 |
| Local macOS 27.2.1 arm64 | R 4.5.3, R 4.6.1 and R-devel r90597 |

All three local R versions also matched 2,550 independent small-sample reference cases. The five hosted check jobs and their individual logs are in the [GitHub Actions run](https://github.com/YujianCHEN219/ExactVaRTest/actions/runs/47562483374).

## Reverse dependencies

On 2026-12-05, the CRAN source package index contained no packages listing ExactVaRTest in Depends, Imports, LinkingTo, Suggests or Enhances.
