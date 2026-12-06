# The R engine packs the tally coefficients into nonoverlapping hexadecimal
# fields. One field is wider than every possible path count at every step.
# Adding two packed integers therefore adds coefficients without cross-carry.
prefix_states_R <- function(n, seed_length, history, seed_hits, hits, marked) {
  steps <- n - seed_length
  fields <- steps %/% 4L + 1L
  base <- gmp::as.bigz(16L)^fields
  zero <- gmp::as.bigz(0L)
  states <- lapply(seq_along(marked)-1L, function(q) gmp::as.bigz(q == history))
  low <- min(hits)
  high <- max(hits)
  lo <- hi <- seed_hits
  for (j in seq_len(steps)) {
    lower <- max(seed_hits, low - (steps-j))
    upper <- min(high, seed_hits+j)
    h <- seq.int(lower,upper)
    previous <- lapply(states, function(row) c(zero,row))
    for (q in seq_along(marked)-1L) {
      bit <- q %% 2L
      source <- h - bit
      idx <- ifelse(source < lo | source > hi, 1L, source-lo+2L)
      left <- q %/% 2L + 1L
      right <- left + length(marked) %/% 2L
      a <- previous[[left]][idx]
      b <- previous[[right]][idx]
      if (bit && marked[left]) a <- a * base
      if (bit && marked[right]) b <- b * base
      states[[q+1L]] <- a + b
    }
    lo <- lower
    hi <- upper
  }
  blocks <- list()
  for (q in seq_along(states)-1L) {
    packed <- as.character(states[[q+1L]][hits-lo+1L], b=16L)
    for (i in which(packed != "0")) {
      text <- packed[i]
      ends <- seq.int(nchar(text),1L,by=-fields)
      values <- substring(text,pmax.int(1L,ends-fields+1L),ends)
      keep <- grepl("[1-9a-fA-F]",values)
      blocks[[length(blocks)+1L]] <- list(hits=rep.int(hits[i],sum(keep)),
          history=rep.int(q,sum(keep)),score=which(keep)-1L,count=paste0("0x",values[keep]))
    }
  }
  fields <- c("hits", "history", "score", "count")
  stats::setNames(lapply(fields, function(key)
    unlist(lapply(blocks, `[[`, key), use.names=FALSE)), fields)
}

# Translate the propagated terminal states into first-order transition counts.
# The shared recursion records a new hit following a marked history. Here the
# one-bit history 0 is marked, so the tally equals the number of 0->1 events.
dp_tables <- function(n, hits, starts, engine) {
  use_r <- engine == "R" || (engine == "auto" &&
    !is.loaded("_ExactVaRTest_prefix_states_cpp",PACKAGE="ExactVaRTest"))
  advance <- if (use_r) prefix_states_R else prefix_states_cpp
  blocks <- list()
  weights <- list()
  for (first in starts) {
    k <- hits[hits >= first & hits <= n-1L+first]
    if (!length(k)) next
    flip <- n-min(k) < max(k)
    targets <- if (flip) n-k else k
    f <- if (flip) 1L-first else first
    z <- advance(n,1L,f,f,as.integer(targets),c(1L,0L))
    if (!length(z$count)) stop("No reachable terminal states for a nonempty sample space.")
    n01 <- z$score
    n11 <- z$hits-f-n01
    n10 <- n01+f-z$history
    n00 <- n-1L-n01-n11-n10
    i <- length(blocks)+1L
    blocks[[i]] <- if (flip) cbind(n11,n10,n01,n00) else cbind(n00,n01,n10,n11)
    weights[[i]] <- gmp::as.bigz(z$count)
  }
  list(tab=unname(do.call(rbind,blocks)), paths=do.call(c,weights))
}

# Marginal DP for whole CC hit-count groups certified to be in the tail.
# Only the most recent modest row is cached, independently of model rate.
hit_marginal <- local({
  size <- NULL
  native <- NULL
  saved <- NULL
  function(m, engine) {
    cpp <- engine != "R" && is.loaded("_ExactVaRTest_prefix_marginal_cpp",PACKAGE="ExactVaRTest")
    if (identical(m,size) && identical(cpp,native)) return(saved)
    if (cpp) {
      row <- gmp::as.bigz(prefix_marginal_cpp(m))
    } else {
      row <- gmp::as.bigz(1L)
      zero <- gmp::as.bigz(0L)
      for (i in seq_len(m)) row <- c(zero,row) + c(row,zero)
    }
    if (m <= 4096L) {
      size <<- m
      native <<- cpp
      saved <<- row
    }
    row
  }
})
