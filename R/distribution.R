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
  out <- as.numeric(log_scores(type, xx, log(a), log1p(-a), m, h, tab))
  small <- which(out <= ctx$error)
  if (length(small)) {
    ratio <- exact_ratio(type, ctx, m, h[small], tab[small, , drop = FALSE])
    out[small] <- as.numeric(wide_lr(ratio))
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
    keys <- as.character(q)
    first <- which(!duplicated(keys))
    rank <- rational_order(q[first])
    members <- match(keys, keys[first[rank]])
    permutation <- order(members)
    ord[pos] <- i[permutation]
    grp[pos] <- pos[members[permutation]]
  }
  list(order = ord, end = which(!duplicated(grp, fromLast = TRUE)))
}

# The denominator is common to all path weights. Accumulate in integers
# before converting each atom to double, including its logarithm.
atom_values <- function(num, den) {
  p <- prob_fraction(num, den)
  den_mp <- Rmpfr::mpfr(den, 128L)
  logp <- as.numeric(log(Rmpfr::mpfr(num, 128L) / den_mp))
  near <- which(2L * num > den)
  if (length(near)) {
    logp[near] <- as.numeric(log1p(-Rmpfr::mpfr(den - num[near], 128L) / den_mp))
    logp[num == den] <- 0
  }
  list(prob = p, log_prob = logp)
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
  if (type == "ind") {
    den <- sum(paths)
    num <- paths
  } else {
    d <- gmp::denominator(ctx$a)
    a <- gmp::numerator(ctx$a)
    den <- d^m
    j <- 0:m
    weights <- a^j * (d - a)^(m - j)
    num <- paths * weights[h + 1L]
  }
  if (type != "uc" || aggregate_uc) {
    group <- group_support(type, ctx, m, h, tab, scores)
    running <- cumsum(num[group$order])[group$end]
    num <- diff(c(gmp::as.bigz(0L), running))
    scores <- scores[group$order[group$end]]
  }
  if (sum(num) != den) stop("Internal error: exact path weights do not sum to one.")
  c(list(LR = scores), atom_values(num, den))
}
