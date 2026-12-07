# cluster_bouts.R ---------------------------------------------------------------
# Pipeline stages 3 (select) and 4 (cluster). No labels are used here.
#
#   select_features(data)          stage 3: feature table -> feature list
#   cluster_bouts(data, features)  stage 4: feature list -> assignment table,
#                                  for every K in a range, plus the K each
#                                  label-free rule picks
#
# Interfaces (each stage hands one table to the next):
#   feature list      $selected of a "feature_selection" object: one row per
#                     feature kept, with the scores behind the choice.
#   assignment table  $assignments of a "bout_clusters" object: one row per
#                     bout, the bout's key and context columns (id, bout,
#                     attachment, label if present ...), then k1, k2, ... the
#                     cluster at every K. Cluster 1 is always the largest.
#
# Method: k-means (Hartigan-Wong, `nstart` random starts) on the selected
# features, normalised exactly as in screen_features() (`norm_method`, then
# z-scaled; see .norm_features() in utils_shared.R). Other algorithms
# (Gaussian mixture, HDBSCAN, HCPC, spectral) are stage B and will slot in
# through `method`.
#
# Choosing K without labels: every rule in choose_k.R is computed over the
# whole range (stability across individuals, gap statistic, Calinski-Harabasz,
# Davies-Bouldin, silhouette) and reported side by side in $k_rules; none is privileged.
#
# Also per K, label-free:
#   id_dependence  Bias-corrected Cramer's V (Bergsma 2013) between cluster
#                  and individual. 0 = every individual uses the clusters in
#                  the same proportions; 1 = each individual has clusters of
#                  its own. High values warn that clusters may track
#                  individuals or tag fit (the vulture Standing split by
#                  attachment) rather than behaviour. Real differences in what
#                  individuals did (only some vultures were filmed on the
#                  ground) also raise it, so read it with cluster_profiles().
#   min_size       Bouts in the smallest cluster.
#
# Cost (question 4): run time in $settings$runtime_s; a fitted k-means model is
# K x p centres plus the normalisation, small enough for a tag.

#' Stage 3: choose the features to cluster on, without labels
#'
#' Three steps, each one sentence for a user:
#'   1. Relevance. Rank every feature by its Laplacian score (He et al. 2005):
#'      a good feature takes similar values in windows that are similar
#'      overall (neighbours in a k-nearest-neighbour graph of the windows).
#'      Lower score = more relevant.
#'      Or (relevance = "mcfs") by Multi-Cluster Feature Selection (Cai et al.
#'      2010; .mcfs_score() in screen_features.R): from the same graph, find
#'      the main directions along which windows fall into groups (several at
#'      once, small groups included), then rank features by how early a
#'      lasso picks them to describe any of those directions. The review of
#'      Solorio-Fernandez et al. 2020 found multi-cluster methods like this
#'      among the best. Needs the glmnet package.
#'   2. Near-copies. Walk down that ranking and keep a feature only if it is not
#'      a near-copy (|Spearman rho| >= cor_threshold) of one already kept. So
#'      of each set of copies, the most relevant one stays. Relevance BEFORE
#'      redundancy: the review of Solorio-Fernandez et al. 2020 found methods
#'      that only remove copies did worst.
#'   3. How many. Cluster the top 3, 5, 10, 20, 40 ... and all kept features
#'      (k-means at every K in `k`) and measure stability across individuals
#'      (as in screen_features()). Keep the smallest number whose stability,
#'      averaged over K, is within `stable_tol` of the best: "the fewest
#'      features whose clusters reappear in other animals".
#' Plus a flag, not a filter: id_share = share of a feature's variation that
#' lies BETWEEN individuals (eta^2 of a one-way ANOVA on the normalised
#' feature). A high value (>= id_flag) can be tag fit or attachment (e.g.
#' posture on backpack vs leg-loop birds) or real individual differences; the
#' user decides (drop_id_driven = TRUE removes them before step 2).
#'
#' The graph for step 1 is built on one representative per near-copy group
#' (complete linkage, as screen_features()), so a family with many copies
#' (e.g. 45 wavelet features) does not decide on its own which windows are
#' neighbours.
#'
#' @param data        Output of calc_features().
#' @param feature_set Feature set(s) to choose from (NULL = all).
#' @param cols        Or explicit feature columns.
#' @param id_col      Individual column (stability folds, id_share).
#' @param n           "stable" (step 3), a number (keep the top n), or Inf (all
#'                    non-copy features).
#' @param n_grid      Numbers of features to try in step 3 (all kept features
#'                    are always tried too).
#' @param k           K values for the stability check in step 3.
#' @param cor_threshold Near-copy threshold.
#' @param norm_method Normalisation (as cluster_bouts()).
#' @param relevance   "laplacian" (default) or "mcfs": how step 1 ranks.
#' @param laplacian_k Neighbours in the graph (both relevance methods).
#' @param mcfs_k      MCFS only: number of graph eigenvectors, i.e. how many
#'                    groups to describe (Cai et al. use the expected number
#'                    of clusters). Default: max(k).
#' @param n_folds     Folds by individual.
#' @param stable_tol  Tolerance for "as stable as the best".
#' @param id_flag     id_share at or above which a feature is flagged.
#' @param drop_id_driven Remove flagged features before step 2.
#' @param rep_prefer  Family order for the graph representatives (as
#'                    screen_features()).
#' @param max_bouts   Larger datasets are represented by a random sample of
#'                    this many bouts for all three steps (the neighbour graph
#'                    grows with the square of the number of bouts). Default
#'                    20,000; vultures and cats are smaller, so unaffected.
#' @param seed,verbose Random seed; progress messages.
#' @return A "feature_selection" object:
#'   $selected  the chosen features in relevance order (pass the object, or
#'              this, to cluster_bouts()): rank, feature, family, stream,
#'              name, laplacian (or mcfs), id_share, id_flag, onboard (what computing it
#'              on a tag needs; see feature_costs.R)
#'   $ranking   every feature: relevance rank, status ("selected",
#'              "near_copy" of `copy_of`, "beyond_n", "id_driven",
#'              "unusable"), laplacian (and mcfs with relevance = "mcfs"),
#'              id_share, onboard
#'   $n_curve   stability for every n and K; $n_summary mean over K per n
#'   $settings  arguments, chosen n, run time.
#'   print(x); plot(x) (stability against n).
select_features <- function(data,
                            feature_set = NULL,
                            cols = NULL,
                            id_col = "id",
                            n = "stable",
                            n_grid = c(3, 5, 10, 20, 40),
                            k = 2:8,
                            cor_threshold = 0.9,
                            norm_method = c("RobustSigmoid", "zScore", "Sigmoid", "MinMax", "MaxAbs"),
                            relevance = c("laplacian", "mcfs"),
                            laplacian_k = 10,
                            mcfs_k = NULL,
                            n_folds = 5,
                            stable_tol = 0.05,
                            id_flag = 0.5,
                            drop_id_driven = FALSE,
                            rep_prefer = c("stat", "pair", "orient", "dba", "vec", "seq", "freq", "wavelet",
                                           "custom", "catch22"),
                            max_bouts = 20000,
                            seed = 123,
                            verbose = TRUE) {
  say <- function(...) if (verbose) rlang::inform(paste0(...))
  t0 <- Sys.time()
  norm_method <- match.arg(norm_method)
  relevance <- match.arg(relevance)
  mcfs_k <- mcfs_k %||% max(k)
  if (inherits(data, "feature_screen")) {
    rlang::abort("select_features() now takes the feature table (calc_features() output), not a screen.")
  }
  if (!(identical(n, "stable") || (is.numeric(n) && length(n) == 1 && n >= 1))) {
    rlang::abort("`n` must be \"stable\", a number >= 1, or Inf.")
  }
  if (!id_col %in% names(data)) rlang::abort(paste0("No `", id_col, "` column; set `id_col`."))
  feat <- .screen_cols(data, feature_set, cols)
  set.seed(seed)
  df <- tibble::as_tibble(data)
  n_bouts <- nrow(df)
  if (n_bouts > max_bouts) {
    df <- df[sort(sample(n_bouts, max_bouts)), ]
    say("Large dataset: using a random sample of ", format(max_bouts, big.mark = ","), " of ",
        format(n_bouts, big.mark = ","), " bouts (max_bouts).")
  }
  ids <- as.character(df[[id_col]])

  # ---- usable features ------------------------------------------------------------
  X <- as.matrix(df[feat]); storage.mode(X) <- "double"
  X[!is.finite(X)] <- NA
  sds <- apply(X, 2, stats::sd, na.rm = TRUE)
  unusable <- feat[colSums(!is.na(X)) < 10 | is.na(sds) | sds == 0]
  use <- setdiff(feat, unusable)
  if (length(use) < 2) rlang::abort("Fewer than 2 usable (non-constant) features.")
  X <- X[, use, drop = FALSE]
  Xn <- .norm_features(X, norm_method, scale_cols = FALSE)
  say("Choosing among ", length(use), " features (", format(nrow(X), big.mark = ","), " bouts, ",
      length(unique(ids)), " individuals)",
      if (length(unusable)) paste0("; ", length(unusable), " constant or empty, ignored") else "", ".")

  # ---- step 1: relevance (Laplacian score or MCFS) ----------------------------------
  red <- .redundancy_groups(X, cor_threshold, prefer = rep_prefer)
  graph_cols <- red$feature[red$is_representative]
  lap <- .laplacian_score(Xn, graph_cols = graph_cols, k = laplacian_k)
  mcfs <- NULL
  if (relevance == "laplacian") {
    ord <- names(sort(lap, na.last = TRUE)) # low = relevant
  } else {
    say("Step 1: MCFS with ", mcfs_k, " graph eigenvectors ...")
    mcfs <- .mcfs_score(Xn, graph_cols = graph_cols, k = laplacian_k, n_eig = mcfs_k)
    ord <- use[order(-mcfs, -attr(mcfs, "tiebreak"))] # high = relevant
  }

  # ---- flag: share of variation between individuals ---------------------------------
  id_share <- vapply(use, function(f) .eta2(Xn[, f], ids), numeric(1))
  flagged <- use[!is.na(id_share) & id_share >= id_flag]

  # ---- step 2: near-copies, in relevance order ----------------------------------------
  R <- apply(X, 2, rank, na.last = "keep", ties.method = "average")
  A <- abs(suppressWarnings(stats::cor(R, use = "pairwise.complete.obs")))
  A[is.na(A)] <- 0
  kept <- character(0); copy_of <- stats::setNames(rep(NA_character_, length(use)), use)
  status <- stats::setNames(rep(NA_character_, length(use)), use)
  for (f in ord) {
    if (drop_id_driven && f %in% flagged) { status[f] <- "id_driven"; next }
    if (length(kept)) {
      m <- A[f, kept]
      if (max(m) >= cor_threshold) {
        status[f] <- "near_copy"; copy_of[f] <- kept[which.max(m)]; next
      }
    }
    kept <- c(kept, f)
  }
  say("Step 1-2: ranked by ", if (relevance == "mcfs") "MCFS" else "Laplacian score", "; ", length(kept), " are not near-copies of a more relevant feature.")

  # ---- step 3: how many --------------------------------------------------------------
  Z_all <- scale(Xn[, kept, drop = FALSE]); Z_all[!is.finite(Z_all)] <- 0
  folds <- .id_folds(ids, n_folds)
  grid <- sort(unique(c(n_grid[n_grid < length(kept)], length(kept))))
  n_curve <- NULL
  if (!is.null(folds) && identical(n, "stable")) {
    say("Step 3: stability across individuals for n = ", paste(grid, collapse = ", "),
        " features, K = ", paste(range(k), collapse = "-"), " ...")
    n_curve <- dplyr::bind_rows(lapply(grid, function(nn) {
      Z <- Z_all[, seq_len(nn), drop = FALSE]
      dplyr::bind_rows(lapply(k, function(kk) {
        a <- vapply(sort(unique(folds)), function(fo) .transfer_ari(Z, folds == fo, kk, nstart = 10), numeric(1))
        tibble::tibble(n = nn, k = kk, stability = mean(a, na.rm = TRUE), stability_sd = stats::sd(a, na.rm = TRUE))
      }))
    }))
  }
  n_summary <- NULL
  if (!is.null(n_curve)) {
    n_summary <- n_curve |>
      dplyr::summarise(stability = mean(.data$stability, na.rm = TRUE), .by = "n")
    best <- max(n_summary$stability, na.rm = TRUE)
    n_use <- min(n_summary$n[n_summary$stability >= best - stable_tol])
    rule <- paste0("smallest n with mean stability (K = ", paste(range(k), collapse = "-"), ") within ",
                   stable_tol, " of the best")
  } else if (identical(n, "stable")) {
    say("Fewer than 2 individuals: no stability check; keeping all ", length(kept), " features.")
    n_use <- length(kept); rule <- "all non-copy features (no stability check possible)"
  } else {
    n_use <- min(n, length(kept)); rule <- if (is.infinite(n)) "all non-copy features" else paste0("top ", n_use)
  }
  sel <- kept[seq_len(n_use)]
  status[kept] <- ifelse(kept %in% sel, "selected", "beyond_n")

  # ---- tables -------------------------------------------------------------------------
  parts <- strsplit(use, "__", fixed = TRUE)
  ranking <- tibble::tibble(
    feature = use,
    family = vapply(parts, `[`, character(1), 1),
    stream = vapply(parts, `[`, character(1), 2),
    name = vapply(parts, `[`, character(1), 3),
    laplacian = unname(lap[use]),
    mcfs = if (is.null(mcfs)) NA_real_ else unname(mcfs[use]),
    relevance_rank = match(use, ord),
    status = unname(status[use]),
    copy_of = unname(copy_of[use]),
    id_share = unname(id_share[use]),
    id_flag = use %in% flagged
  )
  ranking$onboard <- .onboard_class(ranking$family, ranking$name)
  ranking <- ranking[order(ranking$relevance_rank), ]
  if (length(unusable)) {
    ranking <- dplyr::bind_rows(ranking, tibble::tibble(feature = unusable, status = "unusable"))
  }
  selected <- ranking[ranking$status %in% "selected", ]
  selected <- dplyr::mutate(selected, rank = dplyr::row_number(), .before = 1) |>
    dplyr::select("rank", "feature", "family", "stream", "name",
                  dplyr::all_of(if (relevance == "mcfs") "mcfs" else "laplacian"),
                  "id_share", "id_flag", "onboard")
  if (relevance == "laplacian") ranking$mcfs <- NULL

  runtime <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  out <- structure(list(
    selected = selected, ranking = ranking, n_curve = n_curve, n_summary = n_summary,
    settings = list(n = n, n_chosen = n_use, rule = rule, n_grid = grid, k = k, cor_threshold = cor_threshold,
                    norm_method = norm_method, relevance = relevance, laplacian_k = laplacian_k,
                    mcfs_k = if (relevance == "mcfs") attr(mcfs, "n_eig") else NA_integer_, n_folds = n_folds,
                    stable_tol = stable_tol, id_flag = id_flag, drop_id_driven = drop_id_driven,
                    n_candidates = length(use), n_non_copy = length(kept), id_col = id_col, seed = seed,
                    n_bouts = n_bouts, n_bouts_used = nrow(df),
                    runtime_s = runtime)
  ), class = "feature_selection")
  say("Selected ", n_use, " of ", length(use), " features (", rule, ").",
      if (any(selected$id_flag)) paste0(" ", sum(selected$id_flag), " flagged as varying mostly between individuals.") else "")
  out
}

# Share of variation between groups (eta^2 of a one-way ANOVA).
.eta2 <- function(x, g) {
  ok <- !is.na(x)
  x <- x[ok]; g <- g[ok]
  tot <- sum((x - mean(x))^2)
  if (tot <= 0) return(NA_real_)
  mu_g <- stats::ave(x, g)
  sum((mu_g - mean(x))^2) / tot
}

#' @export
print.feature_selection <- function(x, ...) {
  s <- x$settings
  cat("<feature_selection>", s$n_chosen, "of", s$n_candidates, "features;", s$rule, "\n")
  cat("  Relevance:", if (identical(s$relevance, "mcfs")) paste0("MCFS (", s$mcfs_k, " eigenvectors)") else "Laplacian score", "\n")
  cat("  Not near-copies of a more relevant feature:", s$n_non_copy, "\n")
  if (!is.null(x$n_summary)) {
    cat("  Mean stability over K by number of features:",
        paste0(x$n_summary$n, " = ", sprintf("%.2f", x$n_summary$stability), collapse = ", "), "\n")
  }
  sel <- x$selected
  cat("  Selected (most relevant first):\n")
  for (i in seq_len(nrow(sel))) {
    cat(sprintf("    %2d  %-45s %-12s%s\n", sel$rank[i], sel$feature[i], sel$onboard[i],
                if (isTRUE(sel$id_flag[i])) sprintf("  id_share %.2f (flag)", sel$id_share[i]) else ""))
  }
  cat("  Tables: $selected, $ranking, $n_curve, $n_summary | plot(x)\n")
  invisible(x)
}

#' Plot a feature_selection: stability against the number of features
#'
#' @param x   Output of select_features().
#' @param ... Unused.
plot.feature_selection <- function(x, ...) {
  if (is.null(x$n_curve)) rlang::abort("No stability curve (n was fixed, or fewer than 2 individuals).")
  s <- x$settings
  ggplot2::ggplot(x$n_curve, ggplot2::aes(.data$n, .data$stability)) +
    ggplot2::geom_line(ggplot2::aes(group = .data$k, colour = factor(.data$k)), alpha = 0.6) +
    ggplot2::geom_line(data = x$n_summary, colour = "black", linewidth = 1) +
    ggplot2::geom_point(data = x$n_summary, colour = "black", size = 2) +
    ggplot2::geom_point(data = x$n_summary[x$n_summary$n == s$n_chosen, ], colour = "#D55E00", size = 4) +
    ggplot2::scale_x_continuous(trans = "log2", breaks = x$n_summary$n) +
    ggplot2::scale_colour_viridis_d(name = "K", end = 0.9) +
    ggplot2::labs(x = "Number of features (most relevant first, log scale)",
                  y = "Stability across individuals (ARI)",
                  title = paste0("How many features? Chosen: ", s$n_chosen),
                  subtitle = paste0("Black: mean over K = ", paste(range(s$k), collapse = "-"),
                                    ". Orange: the smallest n within ", s$stable_tol, " of the best mean.")) +
    ggplot2::theme_bw() + ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
}

#' Stage 4: cluster bouts for a range of K and apply the label-free K rules
#'
#' @param data        Output of calc_features() (one row per bout).
#' @param features    The output of select_features(), its $selected tibble,
#'                    or a character vector of feature columns.
#' @param k           K values to fit. Include 1 so the gap statistic can say
#'                    "one group".
#' @param method      "kmeans" (only option for now).
#' @param norm_method Normalisation before clustering (as screen_features()).
#' @param id_col      Individual column: folds for stability, id_dependence.
#' @param n_folds     Folds by individual for stability.
#' @param stable_tol  Tolerance for the largest-stable-K rule.
#' @param gap_B       Reference datasets for the gap statistic (0 skips it).
#' @param nstart      k-means random starts for the final fits.
#' @param k_rule      Which rule's K add_clusters() and cluster_profiles() use by
#'                    default: "max" (the largest K any rule picks, in the
#'                    spirit of over-cluster-then-name), or one of
#'                    "largest_stable", "gap", "ch", "silhouette".
#' @param seed        Random seed.
#' @param verbose     Progress messages.
#' @return A "bout_clusters" object: $assignments, $k_table, $k_rules,
#'         $centres (list by K, in normalised units), $features, $settings.
#'         plot(x, "k"); print(x).
cluster_bouts <- function(data,
                          features,
                          k = 1:12,
                          method = c("kmeans"),
                          norm_method = c("RobustSigmoid", "zScore", "Sigmoid", "MinMax", "MaxAbs"),
                          id_col = "id",
                          n_folds = 5,
                          stable_tol = 0.05,
                          gap_B = 20,
                          nstart = 20,
                          k_rule = c("max", "largest_stable", "gap", "ch", "db", "silhouette"),
                          seed = 123,
                          verbose = TRUE) {
  say <- function(...) if (verbose) rlang::inform(paste0(...))
  t0 <- Sys.time()
  method <- match.arg(method)
  norm_method <- match.arg(norm_method)
  k_rule <- match.arg(k_rule)
  if (inherits(features, "feature_selection")) features <- features$selected
  if (is.data.frame(features)) features <- features$feature
  if (!is.data.frame(data)) rlang::abort("`data` must be the tibble returned by calc_features().")
  miss <- setdiff(features, names(data))
  if (length(miss)) rlang::abort(paste0("Feature(s) not in `data`: ", paste(utils::head(miss, 5), collapse = ", ")))
  if (!id_col %in% names(data)) rlang::abort(paste0("No `", id_col, "` column; set `id_col`."))
  k <- sort(unique(as.integer(k)))
  if (any(is.na(k)) || any(k < 1) || any(k >= nrow(data))) {
    rlang::abort("`k` must be whole numbers >= 1 and below the number of bouts.")
  }

  set.seed(seed)
  df <- tibble::as_tibble(data)
  ids <- as.character(df[[id_col]])
  X <- as.matrix(df[features]); storage.mode(X) <- "double"
  X[!is.finite(X)] <- NA
  Xr <- .norm_features(X, norm_method, scale_cols = TRUE)
  say("Clustering ", format(nrow(Xr), big.mark = ","), " bouts from ", length(unique(ids)), " individuals on ",
      ncol(Xr), " features; K = ", paste(range(k), collapse = "-"), " (", method, ").")

  # ---- fits at every K (cluster 1 = largest) --------------------------------------
  fits <- lapply(k, function(kk) {
    if (kk == 1) return(list(cluster = rep(1L, nrow(Xr)), centers = matrix(colMeans(Xr), 1),
                             wss = sum(scale(Xr, scale = FALSE)^2)))
    km <- suppressWarnings(stats::kmeans(Xr, kk, nstart = nstart, iter.max = 100))
    ord <- order(-km$size)
    list(cluster = match(km$cluster, ord), centers = km$centers[ord, , drop = FALSE], wss = km$tot.withinss)
  })
  names(fits) <- paste0("k", k)
  cl_mat <- lapply(fits, `[[`, "cluster")

  # ---- label-free criteria per K ---------------------------------------------------
  k_table <- tibble::tibble(
    k = k,
    min_size = vapply(cl_mat, function(cl) min(tabulate(cl)), numeric(1)),
    wss = vapply(fits, `[[`, numeric(1), "wss")
  )
  folds <- .id_folds(ids, n_folds)
  if (!is.null(folds)) {
    say("Stability across individuals (", length(unique(folds)), " folds by individual) ...")
    st <- lapply(k, function(kk) {
      if (kk == 1) return(c(NA_real_, NA_real_))
      a <- vapply(sort(unique(folds)), function(f) .transfer_ari(Xr, folds == f, kk, nstart = 10), numeric(1))
      c(mean(a, na.rm = TRUE), stats::sd(a, na.rm = TRUE))
    })
    k_table$stability <- vapply(st, `[`, numeric(1), 1)
    k_table$stability_sd <- vapply(st, `[`, numeric(1), 2)
  } else {
    say("Fewer than 2 individuals: stability skipped.")
  }
  gap <- NULL
  if (gap_B > 0) {
    say("Gap statistic, K = 1-", max(k), " (", gap_B, " reference sets) ...")
    gap <- .gap_stat(Xr, k_max = max(k), B = gap_B, seed = seed)
    k_table <- dplyr::left_join(k_table, gap$table[c("k", "gap", "gap_se")], by = "k")
    if (gap$k == 1) say("  Gap statistic picks K = 1: no cluster structure beyond a single group.")
  }
  say("Calinski-Harabasz, Davies-Bouldin, silhouette, dependence on individual ...")
  k_table$ch <- vapply(cl_mat, function(cl) .ch_index(Xr, cl), numeric(1))
  k_table$db <- vapply(cl_mat, function(cl) .db_index(Xr, cl), numeric(1))
  k_table$silhouette <- vapply(cl_mat, function(cl) .silhouette_mean(Xr, cl, seed = seed), numeric(1))
  k_table$id_dependence <- vapply(cl_mat, function(cl) .cramers_v(cl, ids), numeric(1))
  k_rules <- .k_rules(k_table, stable_tol = stable_tol, gap_k = gap$k)
  at_top <- k_rules$rule[k_rules$k %in% max(k)]
  if (length(k) > 2 && length(at_top)) {
    rlang::warn(paste0("Rule(s) ", paste(at_top, collapse = ", "), " picked the largest K tested (", max(k),
                       "): the range may be too narrow, or the rule never settles on these data. Try a wider `k`."))
  }

  # ---- assignment table --------------------------------------------------------------
  ctx <- names(df)[lengths(regmatches(names(df), gregexpr("__", names(df), fixed = TRUE))) != 2]
  assignments <- dplyr::bind_cols(df[ctx], tibble::as_tibble(cl_mat))

  runtime <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  out <- structure(list(
    assignments = assignments,
    k_table = k_table,
    k_rules = k_rules,
    centres = lapply(fits, function(f) { colnames(f$centers) <- features; f$centers }),
    features = features,
    settings = list(method = method, k = k, norm_method = norm_method, id_col = id_col, n_folds = n_folds,
                    stable_tol = stable_tol, gap_B = gap_B, gap_rule = gap$rule, gap_n_used = gap$n_used,
                    nstart = nstart, k_rule = k_rule, seed = seed, n_bouts = nrow(Xr),
                    n_individuals = length(unique(ids)), n_features = ncol(Xr), runtime_s = runtime)
  ), class = "bout_clusters")
  say("Done in ", round(runtime, 1), " s.")
  out
}

# Bias-corrected Cramer's V (Bergsma 2013) between two categorical vectors.
.cramers_v <- function(a, b) {
  tab <- table(a, b)
  tab <- tab[rowSums(tab) > 0, colSums(tab) > 0, drop = FALSE]
  r <- nrow(tab); c <- ncol(tab); n <- sum(tab)
  if (r < 2 || c < 2) return(NA_real_)
  chi2 <- suppressWarnings(stats::chisq.test(tab, correct = FALSE)$statistic)
  phi2 <- max(0, unname(chi2) / n - (r - 1) * (c - 1) / (n - 1))
  rr <- r - (r - 1)^2 / (n - 1); cc <- c - (c - 1)^2 / (n - 1)
  den <- min(rr - 1, cc - 1)
  if (den <= 0) return(NA_real_)
  sqrt(phi2 / den)
}

# The K a bout_clusters object uses by default (its k_rule).
.default_k <- function(x) {
  kr <- x$k_rules[!is.na(x$k_rules$k), ]
  if (!nrow(kr)) rlang::abort("No label-free rule picked a K; give `k`.")
  if (x$settings$k_rule == "max") return(max(kr$k))
  k <- kr$k[kr$rule == x$settings$k_rule]
  if (!length(k)) rlang::abort(paste0("Rule \"", x$settings$k_rule, "\" picked no K; give `k`."))
  k
}

#' @export
print.bout_clusters <- function(x, ...) {
  s <- x$settings
  cat("<bout_clusters>", s$method, "on", s$n_features, "features,", format(s$n_bouts, big.mark = ","), "bouts,",
      s$n_individuals, "individuals; K =", paste(range(s$k), collapse = "-"), "\n")
  kr <- x$k_rules[!is.na(x$k_rules$k), ]
  cat("  K picked by each label-free rule:", paste0(kr$rule, " = ", kr$k, collapse = ", "), "\n")
  cat("  Default K (k_rule = \"", s$k_rule, "\"): ", .default_k(x), "\n", sep = "")
  kd <- x$k_table$id_dependence[x$k_table$k == .default_k(x)]
  if (length(kd) && !is.na(kd)) cat("  Dependence of clusters on individual at that K (Cramer's V):", round(kd, 2), "\n")
  cat("  Run time:", round(s$runtime_s, 1), "s\n")
  cat("  Tables: $assignments, $k_table, $k_rules, $centres | plot(x, 'k')\n")
  invisible(x)
}

#' Plot a bout_clusters object
#'
#' @param x    Output of cluster_bouts().
#' @param type "k": every label-free K rule against K, with the K each picks.
#' @param ...  Unused.
plot.bout_clusters <- function(x, type = c("k"), ...) {
  type <- match.arg(type)
  .plot_k_choice(x$k_table, x$k_rules, x$settings$stable_tol)
}
