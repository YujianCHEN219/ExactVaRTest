# Sort distinct rationals exactly inside an unresolved floating-point cluster.
rational_order <- function(q) {
  merge_sort <- function(i) {
    if (length(i) < 2L) return(i)
    mid <- length(i) %/% 2L
    a <- merge_sort(i[seq_len(mid)])
    b <- merge_sort(i[-seq_len(mid)])
    out <- integer(length(i))
    j <- l <- pos <- 1L
    while (j <= length(a) && l <= length(b)) {
      if (q[a[j]] <= q[b[l]]) {
        out[pos] <- a[j]
        j <- j + 1L
      } else {
        out[pos] <- b[l]
        l <- l + 1L
      }
      pos <- pos + 1L
    }
    out[pos:length(out)] <- c(a[seq_along(a) >= j], b[seq_along(b) >= l])
    out
  }
  merge_sort(seq_along(q))
}

# Report bulk support values at high precision. Small differences from
# zero use the exact rational excess, including exact independence.
support_scores <- function(type, ctx, m, h, tab) {
  j <- Rmpfr::mpfr(seq_len(ctx$n), 128L)
  xx <- c(Rmpfr::mpfr(0L, 128L), j * log(j))
  a <- Rmpfr::mpfr(ctx$a, 128L)
  score <- log_scores(type, xx, log(a), log1p(-a), m, h, tab)
  # The same operation count and magnitude bound as the binary64 screen,
  # scaled from 53 to 128 bits with an extra factor of two for rounding.
  radius <- ctx$error * 2^-74
  out <- as.numeric(score - radius)
  unresolved <- which(out != as.numeric(score + radius))
  if (length(unresolved)) {
    ratio <- exact_ratio(type, ctx, m, h[unresolved], tab[unresolved, , drop = FALSE])
    out[unresolved] <- rounded_lr(ratio)
  }
  out
}

group_support <- function(type, ctx, m, h, tab, scores) {
  ord <- order(scores)
  ordered <- scores[ord]
  grp <- seq_along(ord)
  ends <- c(which(diff(ordered) > ctx$error), length(ord))
  starts <- c(1L, ends[-length(ends)] + 1L)
  for (block in which(ends > starts)) {
    pos <- seq.int(starts[block], ends[block])
    i <- ord[pos]
    q <- exact_ratio(type, ctx, m, h[i], tab[i, , drop = FALSE])
    if (all(q == q[1L])) {
      grp[pos] <- pos[1L]
    } else {
      permutation <- rational_order(q)
      ordered_q <- q[permutation]
      ord[pos] <- i[permutation]
      distinct <- c(TRUE, ordered_q[-1L] != ordered_q[-length(ordered_q)])
      grp[pos] <- pos[cumsum(distinct)]
    }
  }
  list(order = ord, end = which(!duplicated(grp, fromLast = TRUE)))
}

# The denominator is common to all path weights. Accumulate in integers
# before converting each atom to double, including its logarithm.
atom_values <- function(num, den) {
  list(prob = prob_fraction(num, den), log_prob = log_probabilities(num, den))
}

exact_distribution <- function(type, n, alpha, k = NULL, first = NULL, engine = "auto",
                               aggregate_uc = FALSE) {
  if ((type != "uc" && n == 1L) || (type == "ind" && k %in% c(0L, n)))
    return(list(LR = 0, prob = 1, log_prob = 0))
  # A full fixed-first grid has 1 + n*(n-1)/2 terminal rows before LR
  # aggregation. Check R's matrix-row limit before allocating the frontier.
  if (type == "cc" && 1 + as.double(n)*(n-1L)/2 > .Machine$integer.max)
    stop("Too many terminal states for an R matrix.")
  ctx <- score_context(n, if (type == "ind") 0.5 else alpha)
  if (type == "uc") {
    h <- 0:n
    tab <- NULL
    m <- n
    paths <- gmp::chooseZ(n, h)
  } else {
    m <- n - 1L
    state <- if (type == "ind") dp_tables(n, k, 0:1, engine) else
      dp_tables(n, first + 0:m, first, engine)
    tab <- state$tab
    h <- tab[, 2L] + tab[, 4L]
    paths <- state$paths
  }
  scores <- support_scores(type, ctx, m, h, tab)
  aggregate <- type != "uc" || aggregate_uc
  group <- if (aggregate) group_support(type, ctx, m, h, tab, scores) else
    list(order = seq_along(h), end = seq_along(h))
  if (type == "ind") {
    den <- sum(paths)
    running <- cumsum(paths[group$order])[group$end]
    mass <- atom_values(diff(c(gmp::as.bigz(0L), running)), den)
  } else {
    mass <- bernoulli_atoms(ctx$a, m, h, paths, group)
  }
  c(list(LR = scores[group$order[group$end]]), mass)
}

# Order before weighting so that a large common denominator never has
# to be repeated for the whole grid. A group can span any number of chunks.
bernoulli_atoms <- function(a, m, h, paths, group,
                            size = mass_chunk_size(gmp::denominator(a), m)) {
  d <- gmp::denominator(a)
  u <- gmp::numerator(a)
  force(size)
  den <- d^m
  prob <- log_prob <- numeric(length(group$end))
  total <- previous <- gmp::as.bigz(0L)
  for (start in seq(1, length(h), by = size)) {
    last <- min(start + size - 1, length(h))
    i <- group$order[seq(start, last)]
    j <- unique(h[i])
    weights <- u^j * (d - u)^(m - j)
    running <- total + cumsum(paths[i] * weights[match(h[i], j)])
    total <- running[length(running)]
    low <- findInterval(start - 1, group$end) + 1L
    high <- findInterval(last, group$end)
    if (low <= high) {
      at <- seq.int(low, high)
      ends <- running[group$end[at] - start + 1]
      nums <- diff(c(previous, ends))
      mass <- atom_values(nums, den)
      prob[at] <- mass$prob
      log_prob[at] <- mass$log_prob
      previous <- ends[length(ends)]
    }
  }
  if (total != den) stop("Internal error: exact path weights do not sum to one.")
  list(prob = prob, log_prob = log_prob)
}
