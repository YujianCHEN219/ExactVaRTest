# Factor a binary path with fixed endpoints into its positive one-run and
# zero-run lengths. For either symbol, extending the last run or starting
# a new run gives Pascal's recurrence for the number of compositions.
# For requested row v-1, column r-1 gives the number with r positive runs.
composition_dp <- function(v, r) {
  level <- pmax.int(v - 1L, 0L)
  col <- pmin.int(pmax.int(r - 1L, 0L), pmax.int(v - r, 0L))
  # Assemble output blocks only once. Replacing slices of a large bigz
  # vector repeatedly would copy all previously computed counts each time.
  boundary <- which(col <= 1L)
  trivial <- gmp::as.bigz(ifelse(col[boundary] == 0L, 1L, level[boundary]))
  wanted <- which(col > 1L)
  if (!length(wanted)) return(trivial)
  requests <- split(wanted, level[wanted])
  requests <- requests[order(as.integer(names(requests)))]
  blocks <- vector("list", length(requests))
  max_col <- max(col)
  current <- gmp::as.bigz(c(1L, integer(max_col)))
  previous <- 0L
  for (i in seq_along(requests)) {
    target <- as.integer(names(requests)[i])
    # Jump over a gap if rebuilding the needed row is cheaper. Adjacent
    # entries satisfy j*C(m,j) = (m-j+1)*C(m,j-1), with exact division.
    if (as.double(target) - previous > 32L) {
      j <- seq_len(min(target, max_col))
      row <- vector("list", length(j))
      value <- gmp::as.bigz(1L)
      for (column in j) {
        value <- (value * (target - column + 1L)) %/% column
        row[[column]] <- value
      }
      current[j + 1L] <- do.call(c, row)
    } else {
      for (m in seq.int(previous + 1L, target)) {
        j <- seq_len(min(m, max_col))
        current[j + 1L] <- current[j + 1L] + current[j]
      }
    }
    blocks[[i]] <- current[col[requests[[i]]] + 1L]
    previous <- target
  }
  positions <- c(boundary, unlist(requests, use.names = FALSE))
  values <- do.call(c, c(list(trivial), blocks))
  values[order(positions)]
}

path_counts <- function(tab, n, engine = "auto") {
  # Relabelling the rarer symbol as one reduces the prefix grid. Dense
  # grids use the factored DP to avoid a cubic series of prefix updates.
  k <- tab[, 5L]
  first <- tab[, 6L] - tab[, 2L]
  last <- tab[, 6L] - tab[, 3L]
  result <- gmp::as.bigz(integer(length(k)))
  native <- engine != "R" && is.loaded("_ExactVaRTest_prefix_counts_cpp", PACKAGE = "ExactVaRTest")
  for (f in unique(first)) {
    idx <- which(first == f)
    totals <- k[idx]
    flip <- n - min(totals) < max(totals)
    h <- if (flip) n - totals else totals
    r <- tab[idx, if (flip) 7L else 6L]
    work <- as.double(n) * (max(h) + 1.0) * (max(r) + 1.0)
    if (native && work <= 1e7) {
      counts <- prefix_counts_cpp(n, if (flip) 1L - f else f, h, r,
                                  if (flip) 1L - last[idx] else last[idx])
      result[idx] <- gmp::as.bigz(counts)
    } else {
      size <- length(idx)
      counts <- composition_dp(c(totals, n - totals), c(tab[idx, 6L], tab[idx, 7L]))
      result[idx] <- counts[seq_len(size)] * counts[size + seq_len(size)]
    }
  }
  result
}
