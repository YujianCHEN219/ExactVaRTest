scalar_number <- function(x) {
  is.numeric(x) && !is.object(x) && is.null(dim(x)) && length(x) == 1L &&
    !is.na(x)
}

check_size <- function(n) {
  if (!scalar_number(n) || !is.finite(n) || n < 1 ||
      n >= .Machine$integer.max || n != floor(n))
    stop("n must be a positive integer smaller than .Machine$integer.max.")
  as.integer(n)
}

check_alpha <- function(alpha) {
  if (!scalar_number(alpha) || alpha <= 0 || alpha >= 1)
    stop("alpha must be a probability strictly between 0 and 1.")
}

check_sig <- function(sig) {
  if (!scalar_number(sig) || sig < 0 || sig > 1)
    stop("sig must be a probability in [0, 1].")
}

check_prune <- function(prune_threshold) {
  if (!scalar_number(prune_threshold) || prune_threshold < 0 || prune_threshold > 1)
    stop("prune_threshold must be a probability in [0, 1].")
  if (prune_threshold > 0)
    warning("prune_threshold is deprecated and ignored. All states are retained.",
            call. = FALSE)
}

check_condition <- function(type, n, k, first) {
  if (type == "ind" && (!scalar_number(k) || k < 0 || k > n || k != floor(k)))
    stop("Supply k = the observed number of exceptions (an integer from 0 to n).")
  if (type == "cc" && (!scalar_number(first) || !(first %in% 0:1)))
    stop("Supply first = the observed first hit (0 or 1).")
}

sample_counts <- function(x) {
  n <- check_size(length(x))
  if (!(is.numeric(x) || is.logical(x)) || is.object(x) || !is.null(dim(x)) ||
      anyNA(x) || any(!(x %in% 0:1)))
    stop("x must be a nonempty vector of binary hits (0 or 1) without missing values.")
  counts <- tabulate(1L + 2L * x[-n] + x[-1L], nbins = 4L)
  list(n = n, k = sum(x), first = as.integer(x[1L]), table = counts)
}
