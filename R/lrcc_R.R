fb_lrcc_R <- function(n, alpha = 0.05, prune_threshold = 0, ..., first = NULL) {
  lr_cc_dist(n, alpha, prune_threshold, ..., first = first, engine = "R")
}
