# choose_k.R -------------------------------------------------------------------
# Label-free rules for the number of clusters K, shared by screen_features()
# and cluster_bouts(). Each rule looks at a different property, so they can
# disagree; comparing them (and their cost against the K the labels would have
# chosen) is research question 3.
#
#   largest_stable  The largest K whose stability across individuals is within
#                   `stable_tol` of the best (Ben-David et al. 2006; see
#                   screen_features.R). Cannot return K = 1: one cluster is
#                   always perfectly "stable".
#   gap             Gap statistic (Tibshirani, Walther & Hastie 2001): how much
#                   tighter the clusters are than clusters of structureless
#                   reference data of the same spread. The ONLY rule here that
#                   can return K = 1 ("no cluster structure beyond one group"),
#                   e.g. a dataset that holds a single behaviour.
#                   Rule (default "Tibs2001SEmax", the paper's): the smallest K
#                   with gap(K) >= gap(K+1) - SE(K+1).
#   ch              Calinski-Harabasz index (between / within dispersion,
#                   corrected for K and n), as used via NbClust by
#                   Ratsimbazafindranahaka et al. 2024. Highest wins. Undefined
#                   at K = 1, and on large n it often keeps rising with K.
#   db              Davies-Bouldin index (Davies & Bouldin 1979): for each
#                   cluster, its worst "overlap" with another cluster
#                   ((spread of A + spread of B) / distance between their
#                   centres), averaged over clusters. LOWEST wins. Undefined
#                   at K = 1. Like CH it compares spread within clusters with
#                   distance between them, but it looks at each cluster's
#                   closest neighbour, so one pair of overlapping clusters
#                   (e.g. two kinds of Standing) makes it worse.
#   silhouette      Mean silhouette width (Rousseeuw 1987), as used via
#                   factoextra by Di Clemente et al. 2025. Highest wins.
#                   Undefined at K = 1; tends to favour K = 2 when one split
#                   (e.g. moving vs still) dominates.
#
# References
#   Tibshirani R, Walther G, Hastie T (2001) J R Stat Soc B 63:411-423.
#   Calinski T, Harabasz J (1974) Commun Stat 3:1-27.
#   Davies DL, Bouldin DW (1979) IEEE Trans Pattern Anal Mach Intell 1:224-227.
#   Rousseeuw PJ (1987) J Comput Appl Math 20:53-65.

# Gap statistic for K = 1..k_max with k-means. spaceH0 = "scaledPCA" draws the
# reference data in a box aligned with the principal components (Tibshirani's
# recommended version; better than a plain box when features correlate).
# d.power = 2 matches the paper (squared Euclidean). Large data are subsampled
# evenly at random (max_n) to keep it quick; B reference sets.
.gap_stat <- function(X, k_max, B = 20, nstart = 5, max_n = 3000,
                      rule = "Tibs2001SEmax", seed = 123) {
  set.seed(seed)
  if (nrow(X) > max_n) X <- X[sort(sample(nrow(X), max_n)), , drop = FALSE]
  k_max <- min(k_max, nrow(X) - 1)
  km <- function(x, k) {
    list(cluster = suppressWarnings(stats::kmeans(x, k, nstart = nstart, iter.max = 50))$cluster)
  }
  g <- .quiet(cluster::clusGap(X, FUNcluster = km, K.max = k_max, B = B,
                               d.power = 2, spaceH0 = "scaledPCA", verbose = FALSE))
  tab <- as.data.frame(g$Tab)
  k_best <- cluster::maxSE(tab$gap, tab$SE.sim, method = rule)
  list(table = tibble::tibble(k = seq_len(k_max), gap = tab$gap, gap_se = tab$SE.sim,
                              log_w = tab$logW, log_w_ref = tab$E.logW),
       k = as.integer(k_best), rule = rule, n_used = nrow(X), B = B)
}

# Calinski-Harabasz index for one partition (NA for K = 1).
.ch_index <- function(X, cl) {
  k <- length(unique(cl)); n <- nrow(X)
  if (k < 2 || k >= n) return(NA_real_)
  mu <- colMeans(X)
  cen <- rowsum(X, cl) / as.vector(table(cl))
  sz <- as.vector(table(cl))
  b <- sum(sz * rowSums(sweep(cen, 2, mu)^2))
  w <- sum((X - cen[as.character(cl), , drop = FALSE])^2)
  if (w <= 0) return(NA_real_)
  (b / (k - 1)) / (w / (n - k))
}

# Davies-Bouldin index for one partition (NA for K = 1). Spread s_i = mean
# Euclidean distance of a cluster's points to its centre; for each cluster
# take max over j of (s_i + s_j) / distance(centre_i, centre_j); average.
.db_index <- function(X, cl) {
  k <- length(unique(cl))
  if (k < 2 || k >= nrow(X)) return(NA_real_)
  sz <- as.vector(table(cl))
  cen <- rowsum(X, cl) / sz
  d_own <- sqrt(rowSums((X - cen[as.character(cl), , drop = FALSE])^2))
  s <- as.vector(rowsum(d_own, cl)) / sz
  m <- as.matrix(stats::dist(cen))
  r <- outer(s, s, "+") / m
  diag(r) <- NA
  mean(apply(r, 1, max, na.rm = TRUE))
}

# Mean silhouette width for one partition, on a random subsample (distances are
# n^2), NA for K = 1.
.silhouette_mean <- function(X, cl, max_n = 2000, seed = 123) {
  if (length(unique(cl)) < 2) return(NA_real_)
  set.seed(seed)
  idx <- if (nrow(X) > max_n) sort(sample(nrow(X), max_n)) else seq_len(nrow(X))
  if (length(unique(cl[idx])) < 2) return(NA_real_)
  s <- cluster::silhouette(as.integer(factor(cl[idx])), stats::dist(X[idx, , drop = FALSE]))
  mean(s[, "sil_width"])
}

# One row per rule with the K it picks, from a per-K table holding any of the
# columns stability (+ stable_tol), gap / gap_se, ch, db, silhouette.
.k_rules <- function(tab, stable_tol = 0.05, gap_k = NULL) {
  pick_max <- function(col, best = which.max) {
    v <- tab[[col]]
    if (is.null(v) || all(is.na(v))) return(NA_integer_)
    as.integer(tab$k[best(v)])
  }
  ls <- NA_integer_
  if (!is.null(tab$stability) && any(!is.na(tab$stability))) {
    ok <- !is.na(tab$stability)
    near <- tab$stability[ok] >= max(tab$stability[ok]) - stable_tol
    ls <- as.integer(max(tab$k[ok][near]))
  }
  tibble::tibble(
    rule = c("largest_stable", "gap", "ch", "db", "silhouette"),
    k = c(ls, if (is.null(gap_k)) NA_integer_ else as.integer(gap_k), pick_max("ch"),
          pick_max("db", which.min), pick_max("silhouette")),
    can_return_1 = c(FALSE, TRUE, FALSE, FALSE, FALSE)
  )
}

# One panel per rule against K, the K each rule picks marked in orange; with
# labels, a last panel shows agreement with the labels (ARI) for reference.
# Used by plot(<feature_screen>, "k") and plot(<bout_clusters>, "k").
.plot_k_choice <- function(k_choice, k_rules, stable_tol = 0.05) {
  panels <- c(stability = "Stability across individuals (ARI)",
              gap = "Gap statistic (+/- 1 SE)",
              ch = "Calinski-Harabasz index",
              db = "Davies-Bouldin index (lower = better)",
              silhouette = "Mean silhouette width",
              ari_labels = "Agreement with labels (ARI) - not a rule")
  have <- intersect(names(panels), names(k_choice))
  have <- have[vapply(have, function(p) any(!is.na(k_choice[[p]])), logical(1))]
  se <- c(stability = "stability_sd", gap = "gap_se")
  long <- dplyr::bind_rows(lapply(have, function(p) {
    tibble::tibble(k = k_choice$k, value = k_choice[[p]],
                   se = if (p %in% names(se) && se[[p]] %in% names(k_choice)) k_choice[[se[[p]]]] else NA_real_,
                   panel = panels[[p]], rule = p)
  }))
  long <- long[!is.na(long$value), ]
  long$panel <- factor(long$panel, levels = unname(panels[have]))
  picked <- k_rules[!is.na(k_rules$k), c("rule", "k")]
  picked$rule[picked$rule == "largest_stable"] <- "stability"
  marks <- dplyr::inner_join(long, picked, by = c("rule", "k"))
  ggplot2::ggplot(long, ggplot2::aes(.data$k, .data$value)) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$value - .data$se, ymax = .data$value + .data$se),
                           width = 0.2, colour = "grey55", na.rm = TRUE) +
    ggplot2::geom_line(colour = "grey30") +
    ggplot2::geom_point(colour = "grey30", size = 1.6) +
    ggplot2::geom_point(data = marks, colour = "#D55E00", size = 3.5) +
    ggplot2::facet_wrap(~ panel, scales = "free_y", ncol = 1) +
    ggplot2::scale_x_continuous(breaks = sort(unique(long$k))) +
    ggplot2::labs(x = "Number of clusters (K)", y = NULL,
                  title = "Which K does each label-free rule choose?",
                  subtitle = paste0("Orange: the K each rule picks.\n",
                                    "Stability: largest K within ", stable_tol, " of the maximum.\n",
                                    "CH, silhouette: highest value. Davies-Bouldin: lowest.\n",
                                    "Gap: smallest K with gap(K) >= gap(K+1) - SE; the only rule that can pick K = 1.")) +
    ggplot2::theme_bw() +
    ggplot2::theme(strip.text = ggplot2::element_text(hjust = 0), panel.grid.minor = ggplot2::element_blank())
}
