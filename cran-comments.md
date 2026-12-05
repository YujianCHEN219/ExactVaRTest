# ExactVaRTest 0.2.0

## Changes since 0.1.3

The independence test now conditions on the observed number of exceptions. The conditional coverage test uses the likelihood of the transitions given the first observation and calibrates its finite-sample distribution at that initial observation. The two high-level interfaces agree on right-tail ties and rejection decisions. NEWS describes the migration of the low-level interfaces.

## Candidate and checks

The 0.2.0 source archive corresponds to commit `7acddf0` and was built with R 4.6.1 on macOS arm64. It includes the regenerated help for both print methods, describing the output and the class of the invisibly returned object. Its SHA-256 is `d7981f98f10b299d1fd22ee7735e3f3de5cbead1190d637c4fa813bc51ba8ae9`.

Each of the seven hosted jobs verified the archive checksum before running `R CMD check --as-cran`. All seven reported `Status: OK` (0 errors, 0 warnings, 0 notes), including examples, vignette rebuilding, and the PDF and HTML manuals. Each job also installed the archive and ran all 126 package assertions without skips. [GitHub Actions run](https://github.com/YujianCHEN219/ExactVaRTest/actions/runs/47578677942)

| Hosted environment | R versions checked |
|---|---|
| Ubuntu x86_64 | R 4.6.2 and R-devel r91029 |
| Windows x64 | R 4.6.2 and R-devel r90926 |
| macOS arm64 | R 4.5.3, R 4.6.2 and R-devel r91024 |

On local macOS arm64, R 4.5.3, R 4.6.1 and R-devel r90597 each passed all 126 package assertions and 2,550 independent small-sample reference cases. Each also verified the installed help, printed fields and invisible return of the original object for both print methods. The local environment could not resolve external hosts for the CRAN incoming and clock checks. The release and development checks were repeated with remote incoming checks disabled. The completed local checks also reported a temporary file from Apple's `xcrun`. The online check results in the table are from the hosted jobs.

## Reverse dependencies

On 2026-12-05, the CRAN source package index contained no packages listing ExactVaRTest in Depends, Imports, LinkingTo, Suggests or Enhances.
