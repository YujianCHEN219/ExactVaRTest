## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", error = FALSE,
                      fig.width = 7, fig.height = 3.5, fig.align = "center")
library(ExactVaRTest)

## ----example------------------------------------------------------------------
library(ExactVaRTest)
set.seed(42)
x <- rbinom(300, 1, 0.03)
fit <- backtest_all(x, alpha = 0.05, sig = 0.05)
print(fit, digits = 7)

## ----small-ind----------------------------------------------------------------
backtest_lr(c(0, 1, 0, 1), type = "ind")$pval

## ----low-level----------------------------------------------------------------
lr_ind_dist(4L, k = 2L)
pval_lr_ind(2, n = 4L, k = 2L)
pval_lr_cc(2, n = 4L, alpha = 0.25, first = 0L)

## ----underflow----------------------------------------------------------------
tiny <- backtest_lr(rep(1L, 200), alpha = 0.01, type = "uc")
c(p = tiny$pval, log_p = tiny$log_pval)

## ----distributions, fig.cap="Conditional distributions of the transition LR statistics. Each step is a probability atom."----
di <- lr_ind_dist(100L, k = 3L)
dc <- lr_cc_dist(100L, alpha = 0.025, first = 0L)
plot_cdf <- function(lr, mass, df, title) {
  limit <- 12
  keep <- lr <= limit
  plot(c(0, lr[keep], limit), c(0, cumsum(mass[keep]), sum(mass[keep])),
       type = "s", xlim = c(0, limit), ylim = c(0, 1), xlab = "LR statistic",
       ylab = "Cumulative probability", main = title, col = "#006D77", lwd = 2)
  curve(pchisq(x, df), add = TRUE, lty = 2, lwd = 2, col = "#7F3B08")
  legend("bottomright", c("Exact", "Chi-squared"), lty = 1:2, lwd = 2,
         col = c("#006D77", "#7F3B08"), bty = "n", cex = 0.8)
}
op <- par(mfrow = c(1, 2), mar = c(4, 4, 2.2, 0.8))
plot_cdf(di$LR, di$prob, 1, "IND given K = 3")
plot_cdf(dc$LR_cc, dc$prob_cc, 2, "CC given first hit = 0")
par(op)

## ----size---------------------------------------------------------------------
n <- 10L
alpha <- 0.05
paths <- as.matrix(expand.grid(rep(list(0:1), n)))
rejection_rate <- function(paths, type, weight, df) {
  decisions <- apply(paths, 1, function(x) {
    z <- backtest_lr(x, alpha, type, sig = 0.05)
    c(exact = z$reject, asymptotic = z$stat > qchisq(0.95, df))
  })
  as.vector(decisions %*% weight)
}
ind_paths <- paths[rowSums(paths) == 4, , drop = FALSE]
cc_paths <- paths[paths[, 1] == 0, , drop = FALSE]
h <- rowSums(cc_paths[, -1, drop = FALSE])
size <- rbind(
  rejection_rate(ind_paths, "ind", rep(1 / choose(n, 4), nrow(ind_paths)), 1),
  rejection_rate(cc_paths, "cc", alpha^h * (1 - alpha)^(n - 1L - h), 2)
)
dimnames(size) <- list(c("IND given K = 4", "CC given first hit = 0"),
                       c("Exact", "Asymptotic"))
knitr::kable(size, digits = 4)

## ----critical-values----------------------------------------------------------
critical <- read.csv(system.file("extdata", "critical-values.csv",
                                 package = "ExactVaRTest", mustWork = TRUE))
knitr::kable(critical, digits = c(0, 3, 0, 2, 4, 4, 4),
             col.names = c("n", "Model rate", "IND K", "Test level", "IND",
                           "CC, first 0", "CC, first 1"))

## ----sp500, message=FALSE-----------------------------------------------------
library(xts)
prices <- readRDS(system.file("extdata", "GSPC_close.rds",
                              package = "ExactVaRTest", mustWork = TRUE))
returns <- diff(log(as.numeric(prices)))
dates <- as.Date(index(prices))[-1L]
lookback <- 250L
alpha <- 0.01
target <- seq.int(lookback + 1L, length(returns))
threshold <- vapply(target, function(t) {
  history <- returns[seq.int(t - lookback, t - 1L)]
  quantile(history, alpha, type = 7, names = FALSE)
}, numeric(1))
hit <- as.integer(returns[target] < threshold)
test_dates <- dates[target]
stopifnot(all(dates[target - 1L] < test_dates))
data.frame(first_date = min(test_dates), last_date = max(test_dates),
           forecasts = length(hit), exceptions = sum(hit))

## ----sp500-tests--------------------------------------------------------------
sp <- backtest_all(hit, alpha)
print(sp, digits = 7)

## ----rolling------------------------------------------------------------------
width <- 250L
ends <- seq.int(width, length(hit))
window_hits <- function(end) hit[seq.int(end - width + 1L, end)]
key <- vapply(ends, function(end) {
  x <- window_hits(end)
  cells <- tabulate(1L + 2L * x[-width] + x[-1L], nbins = 4L)
  paste(c(x[1L], sum(x), cells), collapse = "/")
}, character(1))
representatives <- which(!duplicated(key))
evaluate_window <- function(end) {
  z <- backtest_all(window_hits(end), alpha)
  c(ind_exact = z$ind$pval, ind_chi = pchisq(z$ind$stat, 1, lower.tail = FALSE),
    cc_exact = z$cc$pval, cc_chi = pchisq(z$cc$stat, 2, lower.tail = FALSE))
}
results <- vapply(ends[representatives], evaluate_window, numeric(4))
rolling <- t(results[, match(key, key[representatives]), drop = FALSE])
window_dates <- test_dates[ends]

## ----rolling-plot, fig.height=5, fig.cap="Rolling p-values by the last trading day of each 250-forecast window. The dotted line marks 5%."----
plot_rolling <- function(exact, asymptotic, title) {
  plot(window_dates, exact, type = "s", ylim = c(0, 1), col = "#006D77",
       lwd = 1.6, xlab = "", ylab = "p-value", main = title)
  lines(window_dates, asymptotic, type = "s", col = "#7F3B08", lty = 2)
  abline(h = 0.05, col = "grey35", lty = 3)
}
op <- par(no.readonly = TRUE)
layout(matrix(1:3, ncol = 1), heights = c(1, 1, 0.13))
par(mar = c(2.5, 4, 2, 0.8))
plot_rolling(rolling[, "ind_exact"], rolling[, "ind_chi"], "Independence")
plot_rolling(rolling[, "cc_exact"], rolling[, "cc_chi"], "Conditional coverage")
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", c("Exact", "Chi-squared", "5% level"),
       col = c("#006D77", "#7F3B08", "grey35"), lty = 1:3,
       bty = "n", horiz = TRUE, cex = 0.85)
par(op)

