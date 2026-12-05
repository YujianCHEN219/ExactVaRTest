fb_lrind_R <- function(n, alpha = 0.05, prune_threshold = 0, ..., k = NULL) {
  lr_ind_dist(n, alpha, prune_threshold, ..., k = k, engine = "R")
}
