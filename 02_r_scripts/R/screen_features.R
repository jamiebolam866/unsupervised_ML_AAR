# screen_features.R ------------------------------------------------------------
# Per-feature screening of a calc_features() output, before feature selection.
# Scores every feature on several complementary criteria, with or without
# behaviour labels, and returns tidy tables you can sort, filter and plot.
#
# Requires: dplyr, tibble, tidyr, rlang, stats, normaliseR, diptest, mclust,
#           RANN; ggplot2 for plot(). (sparcl is not needed: sparse k-means is
#           re-implemented here, see .sparse_kmeans().)
#
# =============================================================================
# CRITERIA
# =============================================================================
# Label-free, K-free (one value per feature)
#   redundancy   Features are clustered on |Spearman correlation| (complete
#                linkage; each column ranked once, so with missing values the
#                ranks use each feature's own non-missing bouts) and cut so every pair inside a group has |rho| >=
#                `cor_threshold` (default 0.9, rabc's cutoff). One
#                representative per group, chosen for interpretability: the
#                member from the first family in `rep_prefer` (default stat,
#                pair, orient, dba, vec, seq, freq, wavelet, custom, catch22),
#                then the most
#                central (highest mean |rho| to the rest, to 3 dp), then the
#                shortest name (so sd beats variance, whose ranks are
#                identical). rep_prefer = NULL: most central only. Within a
#                group the choice barely matters. Downstream multivariate criteria
#                (sparse k-means, set-level stability, the Laplacian graph)
#                use representatives only, so redundant copies of the same
#                signal do not get extra votes.
#   n_distinct   Number of distinct values. Step-valued features (integer lags
#                and counts, histogram bins, FFT bin frequencies, catch22
#                proportions) have few.
#   dip_stat, dip_p
#                Hartigan's dip test of unimodality (diptest). Small p =
#                evidence of more than one mode. Tied values are dithered first
#                (`jitter_ties`, default TRUE: uniform noise of +/- half the
#                median gap between distinct values): without this, the spikes
#                of a step-valued feature are read as modes and integer
#                features come out "multimodal" in every individual. Features
#                with fewer than `min_distinct` (10) distinct values get NA for
#                all multimodality criteria. `log_skewed = TRUE` tests strictly
#                positive features with skewness > 1 on the log scale
#                (`modality_log_scale` = 1 marks them): intensity features
#                (sd, VeDBA) often show "still vs active" as a long right tail
#                rather than a second peak on the raw scale. Modality depends
#                on the scale; neither scale is the "true" one.
#   gmm_components
#                Number of Gaussian mixture components chosen by ICL (mclust,
#                1-5, unequal variances), on the same values as the dip test.
#                ICL = BIC with a penalty for overlapping components; BIC
#                alone kept adding components to fit skew and tails at n in
#                the thousands, so most features hit the cap. Still a count of
#                components, not of modes.
#   within_id_multimodal
#                Share of individuals (with >= `min_bouts_id` bouts) whose own
#                distribution of the feature is multimodal (dip p < 0.05).
#                Separates "modes from behaviour" (present within animals)
#                from "modes from differences between animals or tags".
#                Only informative for individuals that perform several
#                behaviours: an animal recorded doing one thing is unimodal
#                for every feature, however useful the feature is.
#   laplacian    Laplacian score (He, Cai & Niyogi 2005), as in
#                Rdimtools::do.lscore: k-nearest-neighbour graph of bouts
#                (union-symmetrised, heat kernel exp(-d^2 / t)) built on the
#                normalised redundancy representatives; t = mean squared
#                distance to the k neighbours. LOWER = the feature varies more
#                smoothly over the graph, i.e. better preserves local
#                structure. Built with a sparse neighbour search, so it scales
#                to large datasets (Rdimtools builds dense n x n matrices).
#
# Label-free, depends on K (one value per feature per K)
#   sparse_weight
#                Feature weight from sparse k-means (Witten & Tibshirani 2010)
#                on the normalised representatives. 0 = not used. The L1 bound
#                is tuned once by permutation (gap statistic) at the middle K,
#                or set via `sparse_wbound`. `sparse_rule = "one_se"` (default)
#                takes the smallest bound whose gap is within one sd of the
#                largest (Witten & Tibshirani 2010's alternative rule; sparser);
#                "max" takes the largest gap (sparcl's bestw). With "max" on the
#                vultures every feature kept a nonzero weight at every K, so
#                the weights ranked but did not select. The tuning table is in
#                $settings$sparse_tuning, features kept per K in $sparse.
#                Non-representative features get NA
#                (see their group). Same algorithm as
#                sparcl::KMeansSparseCluster / .permute, step for step and with
#                the same random-number use (results match sparcl exactly for
#                a given seed), but the nearest-centre step uses bouts x K
#                distances instead of sparcl's full bouts x bouts distance
#                matrix, which made it ~100x slower on 5,000+ bouts. Like
#                sparcl, the inner k-means updates stop at 10 iterations; the
#                resulting "did not converge" warnings (which sparcl also
#                emits) are silenced.
#   stability    How well a 1-D k-means clustering of this feature transfers
#                between individuals: clusters are fitted on the bouts of
#                some individuals, held-out individuals are assigned to the
#                nearest centre, and that assignment is compared (adjusted
#                Rand index) with clustering the held-out bouts directly.
#                Folds are by individual (`n_folds`). 1 = identical, 0 =
#                chance. Low values flag features whose cut-points differ
#                between animals (e.g. posture offsets from tag placement).
#                CAUTION: high stability does NOT mean the feature has
#                structure. Pure noise with the same distribution in every
#                animal is cut in the same places, so it scores high too.
#                Read it as a filter (low = individual-specific, distrust)
#                alongside multimodality or labelled scores, never alone.
#   Set-level stability (same procedure, all representatives together) is
#   returned per K in $stability, to see which numbers of clusters
#   reproduce across individuals. Read it as a PLATEAU, not a peak: merging
#   real clusters into coarser groups is just as reproducible, so K = 2 is
#   often as stable as the true K (Ben-David, von Luxburg & Pal 2006). In
#   simulations with 6 true clusters the single highest value picked K = 2 in
#   3 of 4 cases; the largest K whose stability stays within `stable_tol`
#   (default 0.05) of the maximum gave 7, 6, 6, 4. That "largest stable K" is
#   what print() reports and what the boundary warning uses.
#
# Labelled (only if `label_col` exists; labels with < `min_n` bouts dropped)
#   fisher       Fisher score: sum_c n_c (mu_c - mu)^2 / sum_c n_c var_c (sample
#                variance), as Rdimtools::do.fscore.
#   kw_epsilon2  Kruskal-Wallis epsilon^2 (rank-based, 0-1).
#   pair_sep_median, pair_sep_min
#                Median / worst separability over behaviour pairs, where
#                separability = max(AUC, 1 - AUC) (0.5 none, 1 perfect).
#                The full feature x pair table is returned in $pairs.
#   clusters vs labels
#                k-means (all representatives, all bouts) at each K, cross-
#                tabulated against the labels ($clusters: k, label, cluster,
#                n) and summarised as the ARI with the labels
#                ($cluster_agreement, and column ari_labels in $stability).
#                Shows WHICH behaviours merge when the stable K is below the
#                number of labels. plot(x, "clusters", k = 5).
#
# =============================================================================
# K (number of clusters) for the K-dependent criteria
# =============================================================================
#   k = NULL  sweep 2 .. min(12, floor(n_bouts / 50)). 12 is about twice a
#             typical labelled ethogram; the size cap keeps clusters large
#             enough (~50 bouts on average) for stable centres. Labels are
#             never used to choose the range, so labelled and wild data are
#             treated alike.
#   k = 6     a single K.   k = 3:20   your own range.
#   A warning is given if the largest stable K is the top of the range (the
#   range may be too narrow).
#
#   K = 1 (a single behaviour, or no cluster structure). Stability cannot
#   test it: one cluster is always perfectly reproducible, so a "largest
#   stable K" rule would always say 1. Instead the gap statistic (Tibshirani
#   et al. 2001) is computed for K = 1 .. max(k) on the same representatives:
#   it compares the clusters with clusters of structureless reference data and
#   is the only rule here that can return 1. Two more common rules, the
#   Calinski-Harabasz and Davies-Bouldin indices and mean silhouette width, are
#   reported per K for comparison. All five rules and the K each picks are in $k_rules; the full
#   per-K table is $k_choice; plot(x, "k"). Rules are in choose_k.R.
#
# =============================================================================
# OUTPUT: a "feature_screen" object (a list of tibbles)
# =============================================================================
#   $summary    one row per feature: identity, redundancy group, every K-free
#               score, and K-dependent scores summarised over K
#               (median / share selected / min).
#   $scores     long: feature, criterion, k (NA if K-free), value.
#   $pairs      feature x behaviour pair separability (labelled data only).
#   $groups     redundancy groups: group, feature, is_representative, rho.
#   $stability  set-level stability per K (mean and sd over folds; plus
#               ari_labels with labels).
#   $k_choice   one row per K = 1 .. max(k): stability, gap (+ SE), CH index,
#               DB index, silhouette (and ari_labels with labels).
#   $k_rules    the K each label-free rule picks: largest_stable, gap, ch, db,
#               silhouette. Only gap can pick K = 1.
#   $sparse     sparse k-means: L1 bound and number of features kept per K.
#   $clusters   label x cluster counts per K (labelled data only).
#   $cluster_agreement  ARI between clusters and labels per K.
#   $assignments  one row per bout: .row (row of `data`, after any max_bouts
#               sampling), every non-feature column of `data` (id, bout, label,
#               attachment ...), and the k-means cluster at every K (columns
#               k2, k3, ...). add_clusters() joins a K back onto the
#               per-sample tsibble for plot_signal().
#   $settings   the arguments used (sparse_tuning: the permutation table).
#   plot(x, type = "stability" | "pairs" | "redundancy" | "clusters")
#
# Normalisation for the clustering/graph criteria: `norm_method` (default
# "RobustSigmoid", via normaliseR) so heavy-tailed features (cv, kurtosis)
# cannot dominate k-means through a few extreme bouts. NAs are replaced by the
# feature's median after normalisation. Dip test, mixture models and labelled
# scores use the raw values (rank-based labelled scores are unaffected).

#' Screen features on several unsupervised (and optional labelled) criteria
#'
#' @param data          Output of calc_features().
#' @param feature_set   Optional set name(s) to screen (via feature_info).
#' @param cols          Optional exact feature columns. Give this or
#'                      `feature_set`; NULL for both = every feature column.
#' @param label_col     Behaviour label column; labelled scores are skipped if
#'                      absent.
#' @param id_col        Individual column, used for folds and within-individual
#'                      multimodality.
#' @param k             NULL (default sweep), a single K, or a vector of K.
#' @param cor_threshold |Spearman rho| above which features count as redundant.
#' @param rep_prefer    Family order for choosing each group's representative
#'                      (most interpretable first); NULL = most central member.
#' @param norm_method   Normalisation for the clustering/graph criteria; one of
#'                      "RobustSigmoid", "zScore", "Sigmoid", "MinMax", "MaxAbs".
#' @param n_folds       Folds (by individual) for the stability criteria.
#' @param min_bouts_id  Minimum bouts for an individual to enter
#'                      within_id_multimodal.
#' @param min_n         Minimum bouts for a label to enter the labelled scores.
#' @param jitter_ties   Dither tied values before the dip test / mixture model.
#' @param min_distinct  Fewer distinct values than this: multimodality NA.
#' @param log_skewed    Test positive, right-skewed features on the log scale.
#' @param laplacian_k   Neighbours in the Laplacian-score graph.
#' @param sparse_wbound L1 bound for sparse k-means; NULL tunes it by
#'                      permutation at the middle K.
#' @param sparse_rule   "one_se" (smallest bound within one sd of the best gap)
#'                      or "max" (largest gap, as sparcl).
#' @param sparse_nperms Permutations for that tuning.
#' @param feature_stability Compute per-feature stability (the slowest part).
#' @param stable_tol    Tolerance below the maximum set-level stability within
#'                      which a K counts as "stable" (see file header).
#' @param gap_B         Reference datasets for the gap statistic (K = 1 test);
#'                      0 skips it. 20 is enough to rank K; use 50+ for a
#'                      final answer.
#' @param max_bouts     Optional cap on bouts, sampled evenly across
#'                      individuals, for very large datasets.
#' @param seed          Random seed (k-means starts, folds, permutations).
#' @param verbose       Progress messages.
#' @return A "feature_screen" object (see file header).
#' @examples
#' scr <- screen_features(vulture_features)
#' scr$summary |> dplyr::arrange(laplacian)
#' plot(scr, "stability")
screen_features <- function(
  data,
  feature_set = NULL,
  cols = NULL,
  label_col = "label",
  id_col = "id",
  k = NULL,
  cor_threshold = 0.9,
  rep_prefer = c(
    "stat",
    "pair",
    "orient",
    "dba",
    "vec",
    "seq",
    "freq",
    "wavelet",
    "custom",
    "catch22"
  ),
  norm_method = c("RobustSigmoid", "zScore", "Sigmoid", "MinMax", "MaxAbs"),
  n_folds = 5,
  min_bouts_id = 30,
  min_n = 10,
  jitter_ties = TRUE,
  min_distinct = 10,
  log_skewed = FALSE,
  laplacian_k = 10,
  sparse_wbound = NULL,
  sparse_rule = c("one_se", "max"),
  sparse_nperms = 10,
  feature_stability = TRUE,
  stable_tol = 0.05,
  gap_B = 20,
  max_bouts = NULL,
  seed = 123,
  verbose = TRUE
) {
  say <- function(...) if (verbose) rlang::inform(paste0(...))
  t0 <- Sys.time()
  norm_method <- match.arg(norm_method)
  sparse_rule <- match.arg(sparse_rule)

  # ---- checks and feature columns ----------------------------------------------
  if (!is.data.frame(data)) {
    rlang::abort("`data` must be the tibble returned by calc_features().")
  }
  if (!id_col %in% names(data)) {
    rlang::abort(paste0(
      "No `",
      id_col,
      "` column (individuals); set `id_col`."
    ))
  }
  if (
    !is.numeric(cor_threshold) ||
      length(cor_threshold) != 1 ||
      cor_threshold <= 0 ||
      cor_threshold >= 1
  ) {
    rlang::abort("`cor_threshold` must be a single number between 0 and 1.")
  }
  feat <- .screen_cols(data, feature_set, cols)
  if (length(feat) < 2) {
    rlang::abort("Need at least 2 feature columns to screen.")
  }

  set.seed(seed)
  df <- tibble::as_tibble(data)
  if (!is.null(max_bouts) && nrow(df) > max_bouts) {
    df <- .sample_by_id(df, id_col, max_bouts)
    say(
      "Using ",
      format(nrow(df), big.mark = ","),
      " bouts sampled evenly across individuals (max_bouts)."
    )
  }
  n <- nrow(df)
  ids <- as.character(df[[id_col]])

  X <- as.matrix(df[feat])
  storage.mode(X) <- "double"
  X[!is.finite(X)] <- NA
  n_ok <- colSums(!is.na(X))
  sds <- apply(X, 2, stats::sd, na.rm = TRUE)
  unusable <- feat[n_ok < 10 | is.na(sds) | sds == 0]
  if (length(unusable)) {
    say(
      length(unusable),
      " feature(s) constant or (almost) all NA, not scored: ",
      paste(utils::head(unusable, 5), collapse = ", "),
      if (length(unusable) > 5) ", ..." else ""
    )
  }
  use <- setdiff(feat, unusable)
  if (length(use) < 2) {
    rlang::abort("Fewer than 2 usable (non-constant) features.")
  }
  X <- X[, use, drop = FALSE]

  # normalised matrix for clustering / graph criteria
  Xn <- .norm_features(X, norm_method, scale_cols = FALSE)

  # ---- K range --------------------------------------------------------------------
  if (is.null(k)) {
    k_max <- min(12, floor(n / 50))
    if (k_max < 2) {
      rlang::abort(
        "Too few bouts for the default K range (needs >= 100); give `k` explicitly."
      )
    }
    k <- 2:k_max
  }
  k <- sort(unique(as.integer(k)))
  if (any(is.na(k)) || any(k < 2) || any(k >= n)) {
    rlang::abort(
      "`k` must be whole numbers >= 2 and below the number of bouts."
    )
  }
  say(
    "Screening ",
    length(use),
    " features on ",
    format(n, big.mark = ","),
    " bouts from ",
    length(unique(ids)),
    " individuals; K = ",
    if (length(k) > 1) paste0(min(k), "-", max(k)) else k,
    "."
  )

  scores <- list()
  add <- function(criterion, values, kk = NA_integer_) {
    scores[[length(scores) + 1]] <<- tibble::tibble(
      feature = names(values),
      criterion = criterion,
      k = as.integer(kk),
      value = unname(as.numeric(values))
    )
  }

  # ---- 1. redundancy ----------------------------------------------------------------
  say("Redundancy groups (|Spearman rho| >= ", cor_threshold, ") ...")
  red <- .redundancy_groups(X, cor_threshold, prefer = rep_prefer)
  reps <- red$feature[red$is_representative]
  say("  ", length(use), " features -> ", length(reps), " groups.")

  # ---- 2. multimodality -------------------------------------------------------------
  say("Multimodality (dip test, mixture models, within individuals) ...")
  n_dist <- vapply(
    use,
    function(f) length(unique(stats::na.omit(X[, f]))),
    numeric(1)
  )
  add("n_distinct", n_dist)
  # values as the modality tests see them (log / dithered), bout order kept
  M <- X
  logged <- stats::setNames(rep(NA, length(use)), use)
  for (f in use) {
    ok <- !is.na(X[, f])
    v <- .modality_values(X[ok, f], log_skewed, jitter_ties, min_distinct)
    if (is.null(v)) {
      M[, f] <- NA
      next
    }
    M[ok, f] <- v
    logged[f] <- attr(v, "logged")
  }
  few <- sum(n_dist < min_distinct)
  if (few) {
    say(
      "  ",
      few,
      " feature(s) with < ",
      min_distinct,
      " distinct values: multimodality not assessed (NA)."
    )
  }
  if (jitter_ties) {
    say(
      "  Tied values dithered before the dip test and mixture models (jitter_ties = TRUE)."
    )
  }
  if (log_skewed) {
    add("modality_log_scale", stats::setNames(as.numeric(logged), use))
    say(
      "  ",
      sum(logged, na.rm = TRUE),
      " positive right-skewed feature(s) tested on the log scale."
    )
  }
  dip <- t(vapply(
    use,
    function(f) {
      x <- M[, f]
      x <- x[!is.na(x)]
      if (!length(x)) {
        return(c(stat = NA_real_, p = NA_real_))
      }
      d <- suppressWarnings(diptest::dip.test(x))
      c(stat = unname(d$statistic), p = d$p.value)
    },
    numeric(2)
  ))
  add("dip_stat", dip[, "stat"])
  add("dip_p", dip[, "p"])
  add(
    "gmm_components",
    vapply(use, function(f) .gmm_components(M[, f]), numeric(1))
  )
  id_tab <- table(ids)
  big_ids <- names(id_tab)[id_tab >= min_bouts_id]
  if (length(big_ids)) {
    add(
      "within_id_multimodal",
      vapply(
        use,
        function(f) {
          p <- vapply(
            big_ids,
            function(i) {
              x <- M[ids == i, f]
              x <- x[!is.na(x)]
              if (length(x) < min_bouts_id || stats::sd(x) == 0) {
                return(NA_real_)
              }
              suppressWarnings(diptest::dip.test(x)$p.value)
            },
            numeric(1)
          )
          if (all(is.na(p))) NA_real_ else mean(p < 0.05, na.rm = TRUE)
        },
        numeric(1)
      )
    )
  } else {
    say(
      "  No individual has >= ",
      min_bouts_id,
      " bouts; within_id_multimodal skipped."
    )
  }

  # ---- 3. Laplacian score ----------------------------------------------------------
  say("Laplacian score (", laplacian_k, "-nearest-neighbour graph) ...")
  add("laplacian", .laplacian_score(Xn, graph_cols = reps, k = laplacian_k))

  # ---- 4. sparse k-means -------------------------------------------------------------
  say("Sparse k-means over K ...")
  Xr <- scale(Xn[, reps, drop = FALSE])
  Xr[!is.finite(Xr)] <- 0
  wb <- sparse_wbound
  tuning <- NULL
  if (is.null(wb)) {
    k_mid <- k[ceiling(length(k) / 2)]
    perm <- suppressWarnings(.sparse_kmeans_permute(
      Xr,
      K = k_mid,
      nperms = sparse_nperms
    ))
    wb <- if (sparse_rule == "one_se") perm$onese_w else perm$bestw
    tuning <- tibble::tibble(
      wbound = perm$wbounds,
      gap = perm$gaps,
      gap_sd = perm$sdgaps,
      n_nonzero = perm$nnonzerows,
      chosen = perm$wbounds == wb
    )
    say(
      "  L1 bound tuned by permutation at K = ",
      k_mid,
      " (rule \"",
      sparse_rule,
      "\"): ",
      round(wb, 2),
      " (range 1 to ",
      round(sqrt(ncol(Xr)), 2),
      "; ",
      perm$nnonzerows[perm$wbounds == wb],
      " of ",
      ncol(Xr),
      " features kept at that K)."
    )
  }
  sparse_k <- list()
  for (kk in k) {
    fit <- suppressWarnings(.sparse_kmeans(Xr, K = kk, wbounds = wb))
    add("sparse_weight", stats::setNames(fit[[1]]$ws, reps), kk)
    sparse_k[[length(sparse_k) + 1]] <- tibble::tibble(
      k = kk,
      wbound = wb,
      n_selected = sum(fit[[1]]$ws > 0),
      n_features = length(reps)
    )
  }
  sparse_k <- dplyr::bind_rows(sparse_k)

  # ---- 5. stability across individuals ------------------------------------------------
  folds <- .id_folds(ids, n_folds)
  stab_k <- NULL
  if (is.null(folds)) {
    say("Fewer than 2 individuals: stability skipped.")
  } else {
    say(
      "Stability across individuals (",
      length(unique(folds)),
      " folds by individual) ..."
    )
    stab_k <- dplyr::bind_rows(lapply(k, function(kk) {
      a <- vapply(
        sort(unique(folds)),
        function(f) .transfer_ari(Xr, folds == f, kk, nstart = 10),
        numeric(1)
      )
      tibble::tibble(
        k = kk,
        stability = mean(a, na.rm = TRUE),
        sd = stats::sd(a, na.rm = TRUE)
      )
    }))
    stab_k$near_max <- stab_k$stability >=
      max(stab_k$stability, na.rm = TRUE) - stable_tol
    largest_stable <- max(stab_k$k[stab_k$near_max %in% TRUE])
    if (length(k) > 2 && largest_stable == max(k)) {
      rlang::warn(paste0(
        "Stability is still near its maximum at the largest K tested (",
        max(k),
        "); the range may be too narrow. Try a wider `k`."
      ))
    }
    if (isTRUE(feature_stability)) {
      for (kk in k) {
        add(
          "stability",
          vapply(
            use,
            function(f) {
              x <- Xn[, f, drop = FALSE]
              if (length(unique(x)) <= kk) {
                return(NA_real_)
              }
              mean(
                vapply(
                  sort(unique(folds)),
                  function(fo) .transfer_ari(x, folds == fo, kk, nstart = 3),
                  numeric(1)
                ),
                na.rm = TRUE
              )
            },
            numeric(1)
          ),
          kk
        )
      }
    }
  }

  # ---- k-means on all representatives, all bouts, per K (kept per bout) ---------------
  km_all <- lapply(k, function(kk) {
    suppressWarnings(stats::kmeans(Xr, kk, nstart = 10, iter.max = 50))$cluster
  })
  names(km_all) <- paste0("k", k)
  # every non-feature column of `data` (keys such as id and bout, and context
  # such as label or attachment), so add_clusters() can join clusters back
  ctx <- names(df)[
    lengths(regmatches(names(df), gregexpr("__", names(df), fixed = TRUE))) != 2
  ]
  assignments <- dplyr::bind_cols(
    tibble::tibble(.row = seq_len(n)),
    df[ctx],
    tibble::as_tibble(km_all)
  )

  # ---- 5b. choosing K: gap statistic (can say K = 1), CH, DB, silhouette ---------------
  gap <- NULL
  if (gap_B > 0) {
    say("Gap statistic, K = 1-", max(k), " (", gap_B, " reference sets) ...")
    gap <- .gap_stat(Xr, k_max = max(k), B = gap_B, seed = seed)
    if (gap$k == 1) {
      say(
        "  Gap statistic picks K = 1: no cluster structure beyond a single group."
      )
    }
  }
  k_choice <- tibble::tibble(
    k = if (is.null(gap)) k else sort(unique(c(gap$table$k, k)))
  )
  k_choice$ch <- vapply(
    k_choice$k,
    function(kk) {
      if (kk %in% k) .ch_index(Xr, km_all[[paste0("k", kk)]]) else NA_real_
    },
    numeric(1)
  )
  k_choice$db <- vapply(
    k_choice$k,
    function(kk) {
      if (kk %in% k) .db_index(Xr, km_all[[paste0("k", kk)]]) else NA_real_
    },
    numeric(1)
  )
  k_choice$silhouette <- vapply(
    k_choice$k,
    function(kk) {
      if (kk %in% k) {
        .silhouette_mean(Xr, km_all[[paste0("k", kk)]], seed = seed)
      } else {
        NA_real_
      }
    },
    numeric(1)
  )
  if (!is.null(gap)) {
    k_choice <- dplyr::left_join(
      k_choice,
      gap$table[c("k", "gap", "gap_se")],
      by = "k"
    )
  }
  if (!is.null(stab_k)) {
    k_choice <- dplyr::left_join(
      k_choice,
      stab_k[c("k", "stability", "sd")],
      by = "k"
    ) |>
      dplyr::rename(stability_sd = "sd")
  }
  k_choice <- dplyr::relocate(
    k_choice,
    dplyr::any_of(c("k", "stability", "stability_sd", "gap", "gap_se"))
  )
  k_rules <- .k_rules(k_choice, stable_tol = stable_tol, gap_k = gap$k)

  # ---- 6. labelled scores --------------------------------------------------------------
  pairs <- NULL
  clusters <- NULL
  ari_lab <- NULL
  has_label <- !is.null(label_col) && label_col %in% names(df)
  n_labels <- NA_integer_
  if (has_label) {
    lab <- as.character(df[[label_col]])
    cnt <- table(lab[!is.na(lab)])
    keep_lab <- sort(names(cnt)[cnt >= min_n])
    if (length(keep_lab) >= 2) {
      n_labels <- length(keep_lab)
      say("Labelled scores on ", n_labels, " behaviours ...")
      in_lab <- !is.na(lab) & lab %in% keep_lab
      L <- lab[in_lab]
      lab_sc <- t(vapply(
        use,
        function(f) .label_scores(X[in_lab, f], L),
        numeric(2)
      ))
      add("fisher", lab_sc[, "fisher"])
      add("kw_epsilon2", lab_sc[, "kw_epsilon2"])
      prs <- utils::combn(keep_lab, 2, simplify = FALSE)
      pairs <- dplyr::bind_rows(lapply(use, function(f) {
        x <- X[in_lab, f]
        tibble::tibble(
          feature = f,
          label_a = vapply(prs, `[`, character(1), 1),
          label_b = vapply(prs, `[`, character(1), 2),
          separability = vapply(
            prs,
            function(p) .separability(x[L == p[1]], x[L == p[2]]),
            numeric(1)
          )
        )
      }))
      ps <- pairs |>
        dplyr::summarise(
          med = stats::median(.data$separability, na.rm = TRUE),
          min = min(.data$separability, na.rm = TRUE),
          .by = "feature"
        )
      add("pair_sep_median", stats::setNames(ps$med, ps$feature))
      add("pair_sep_min", stats::setNames(ps$min, ps$feature))

      # which behaviours end up together? k-means on all representatives at
      # each K (all bouts), cross-tabulated against the labels afterwards
      say("Clusters vs labels over K ...")
      clus <- lapply(k, function(kk) {
        cl <- km_all[[paste0("k", kk)]][in_lab]
        list(
          ari = .ari(cl, L),
          tab = tibble::as_tibble(as.data.frame(
            table(label = L, cluster = cl),
            stringsAsFactors = FALSE
          )) |>
            dplyr::mutate(
              k = kk,
              cluster = as.integer(.data$cluster),
              n = as.integer(.data$Freq)
            ) |>
            dplyr::select("k", "label", "cluster", "n")
        )
      })
      clusters <- dplyr::bind_rows(lapply(clus, `[[`, "tab"))
      ari_lab <- tibble::tibble(
        k = k,
        ari_labels = vapply(clus, `[[`, numeric(1), "ari")
      )
      if (!is.null(stab_k)) {
        stab_k <- dplyr::left_join(stab_k, ari_lab, by = "k")
      }
      k_choice <- dplyr::left_join(k_choice, ari_lab, by = "k")
    } else {
      say(
        "Fewer than 2 behaviours with >= ",
        min_n,
        " bouts; labelled scores skipped."
      )
    }
  }

  # ---- assemble -------------------------------------------------------------------------
  scores <- dplyr::bind_rows(scores)
  out <- structure(
    list(
      summary = .screen_summary(scores, red, feat, unusable, data),
      scores = scores,
      pairs = pairs,
      groups = red,
      stability = stab_k,
      k_choice = k_choice,
      k_rules = k_rules,
      sparse = sparse_k,
      clusters = clusters,
      cluster_agreement = ari_lab,
      assignments = assignments,
      settings = list(
        k = k,
        cor_threshold = cor_threshold,
        rep_prefer = rep_prefer,
        norm_method = norm_method,
        stable_tol = stable_tol,
        n_folds = n_folds,
        laplacian_k = laplacian_k,
        gap_B = gap_B,
        gap_rule = if (is.null(gap)) NA_character_ else gap$rule,
        gap_n_used = if (is.null(gap)) NA_integer_ else gap$n_used,
        jitter_ties = jitter_ties,
        min_distinct = min_distinct,
        log_skewed = log_skewed,
        sparse_wbound = wb,
        sparse_rule = if (is.null(sparse_wbound)) sparse_rule else "user",
        sparse_tuning = tuning,
        n_bouts = n,
        n_individuals = length(unique(ids)),
        n_labels = n_labels,
        label_col = if (has_label) label_col else NA_character_,
        seed = seed
      )
    ),
    class = "feature_screen"
  )
  say(
    "Done in ",
    round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1),
    " s."
  )
  out
}

# =============================================================================
# Criteria helpers
# =============================================================================

# Complete-linkage clustering on 1 - |Spearman rho|; every pair within a group
# has |rho| >= threshold. Representative = highest mean |rho| to the others.
.redundancy_groups <- function(X, threshold, prefer = NULL) {
  R <- apply(X, 2, rank, na.last = "keep", ties.method = "average") # rank once, then Pearson
  r <- suppressWarnings(stats::cor(R, use = "pairwise.complete.obs"))
  r[is.na(r)] <- 0
  a <- abs(r)
  grp <- if (ncol(X) > 1) {
    stats::cutree(
      stats::hclust(stats::as.dist(1 - a), method = "complete"),
      h = 1 - threshold
    )
  } else {
    stats::setNames(1L, colnames(X))
  }
  # renumber groups in column order
  grp <- match(grp, unique(grp))
  res <- tibble::tibble(feature = colnames(X), group = grp)
  res$group_size <- as.integer(table(grp)[as.character(grp)])
  res$mean_abs_rho <- vapply(
    seq_len(ncol(X)),
    function(j) {
      m <- which(grp == grp[j] & seq_len(ncol(X)) != j)
      if (length(m)) mean(a[j, m]) else NA_real_
    },
    numeric(1)
  )
  res$is_representative <- FALSE
  fam <- sub("__.*", "", res$feature)
  for (g in unique(grp)) {
    m <- which(grp == g)
    if (length(m) > 1 && length(prefer)) {
      # most interpretable family present, then most central (3 dp, so exact
      # rank twins such as sd / variance tie), then the shortest name
      fr <- match(fam[m], prefer)
      fr[is.na(fr)] <- length(prefer) + 1
      m <- m[fr == min(fr)]
      cen <- round(res$mean_abs_rho[m], 3)
      m <- m[cen == max(cen)]
      m <- m[order(nchar(res$feature[m]))][1]
    }
    best <- if (length(m) == 1) m else m[which.max(res$mean_abs_rho[m])]
    res$is_representative[best] <- TRUE
  }
  res$representative <- res$feature[res$is_representative][match(
    res$group,
    res$group[res$is_representative]
  )]
  res
}

# Number of components by ICL (BIC minus an entropy penalty for overlapping
# components). BIC alone kept adding components to model skewness and tails
# at n in the thousands (most features hit the cap); ICL favours components
# that are actually separated.
.gmm_components <- function(x, max_n = 3000, G = 1:5) {
  x <- x[!is.na(x)]
  if (length(x) > max_n) {
    x <- sample(x, max_n)
  }
  if (length(unique(x)) < 5) {
    return(NA_real_)
  }
  # ICL computed here as in mclust::mclustICL / icl.Mclust (identical values):
  # mclustICL itself calls mclustBIC unqualified, so it fails unless mclust is attached
  icl <- tryCatch(
    .quiet({
      bic <- mclust::mclustBIC(x, G = G, modelNames = "V", verbose = FALSE)
      vapply(
        seq_along(G),
        function(i) {
          if (is.na(bic[i, 1])) {
            return(NA_real_)
          }
          s <- mclust::summaryMclustBIC(bic, x, G = G[i], modelNames = "V")
          if (is.null(s$z)) s$bic else s$bic + 2 * sum(log(apply(s$z, 1, max)))
        },
        numeric(1)
      )
    }),
    error = function(e) NULL
  )
  if (is.null(icl) || all(is.na(icl))) {
    return(NA_real_)
  }
  as.numeric(G[which.max(icl)]) # larger is better, as mclust's BIC
}

# Prepare one feature for the modality tests: optional log for strictly
# positive right-skewed features, then dithering of tied values. Ties (integer
# counts, lags, histogram bins, quantised raw data) form spikes that the dip
# test reads as modes; adding uniform noise of +/- half the typical gap between
# distinct values turns a step-valued feature back into the continuous
# distribution it approximates. NULL if too few distinct values to judge.
.modality_values <- function(x, log_skewed, jitter_ties, min_distinct) {
  x <- x[!is.na(x)]
  u <- sort(unique(x))
  if (length(u) < min_distinct) {
    return(NULL)
  }
  logged <- FALSE
  if (log_skewed && u[1] > 0) {
    d <- x - mean(x)
    if (mean(d^3) / mean(d^2)^1.5 > 1) {
      x <- log(x)
      u <- sort(unique(x))
      logged <- TRUE
    }
  }
  if (jitter_ties && length(u) < length(x)) {
    h <- stats::median(diff(u)) / 2
    x <- x + stats::runif(length(x), -h, h)
  }
  structure(x, logged = logged)
}

# k-nearest-neighbour graph of the bouts, shared by the Laplacian score and
# MCFS: edge weight S_ij = exp(-d_ij^2 / t) for union-symmetrised neighbours
# (each unordered pair once). Returns the edge list (i, j, w), each bout's
# degree (sum of its edge weights) and n.
.knn_graph <- function(G, k = 10, t = NULL) {
  n <- nrow(G)
  kk <- min(k + 1, n)
  nn <- RANN::nn2(G, k = kk)
  i <- rep(seq_len(n), kk - 1)
  j <- as.vector(nn$nn.idx[, -1, drop = FALSE])
  d2 <- as.vector(nn$nn.dists[, -1, drop = FALSE])^2
  if (is.null(t)) {
    t <- mean(d2)
  }
  if (!is.finite(t) || t <= 0) {
    t <- 1
  }
  key <- paste(pmin(i, j), pmax(i, j))
  keep <- !duplicated(key) & i != j
  i <- i[keep]
  j <- j[keep]
  w <- exp(-d2[keep] / t)
  deg <- vapply(
    split(c(w, w), factor(c(i, j), levels = seq_len(n))),
    sum,
    numeric(1)
  )
  list(i = i, j = j, w = w, deg = deg, n = n)
}

# Laplacian score (He et al. 2005), as Rdimtools::do.lscore but with a sparse
# k-NN graph (.knn_graph()). Lower = more relevant.
.laplacian_score <- function(Xn, graph_cols, k = 10, t = NULL) {
  g <- .knn_graph(Xn[, graph_cols, drop = FALSE], k = k, t = t)
  vapply(
    colnames(Xn),
    function(f) {
      fr <- Xn[, f]
      ft <- fr - sum(fr * g$deg) / sum(g$deg)
      num <- sum(g$w * (ft[g$i] - ft[g$j])^2) # f' L f for the symmetric graph
      den <- sum(g$deg * ft^2)
      if (den <= 0) NA_real_ else num / den
    },
    numeric(1)
  )
}

# Multi-Cluster Feature Selection (MCFS; Cai, Zhang & He 2010).
#   1. The same k-NN graph as the Laplacian score.
#   2. Its spectral embedding: the n_eig smoothest non-trivial eigenvectors of
#      the graph (generalised problem L y = lambda D y). Each eigenvector is a
#      "direction" along which the bouts fall into groups; together they
#      describe several clusters at once, small ones included.
#   3. For each eigenvector, a lasso regression of it on all features. The
#      lasso lets features in one at a time, the most useful first.
#   4. A feature's score is how early it enters for ANY eigenvector (the
#      largest lambda at which its coefficient becomes non-zero, as a share of
#      that path's first lambda): 1 = first in, 0 = never. Higher = more
#      relevant. Ties (e.g. never entered) are broken by the largest absolute
#      coefficient at the end of the path.
# Cai et al. score max |coefficient| at a fixed number of features d; the entry
# order gives the same top features for every d at once, which step 3 of
# select_features() needs (it tries several numbers of features).
# Needs RSpectra (eigenvectors of a sparse matrix) and glmnet (lasso).
.mcfs_score <- function(Xn, graph_cols, k = 10, n_eig = 8, t = NULL) {
  rlang::check_installed(c("RSpectra", "glmnet", "Matrix"), reason = "for MCFS.")
  g <- .knn_graph(Xn[, graph_cols, drop = FALSE], k = k, t = t)
  # D^-1/2 W D^-1/2: its largest eigenvectors v give y = D^-1/2 v, the smallest
  # of L y = lambda D y. The largest (lambda = 0, constant y) is dropped.
  dh <- 1 / sqrt(pmax(g$deg, 1e-12))
  S <- Matrix::sparseMatrix(
    i = c(g$i, g$j),
    j = c(g$j, g$i),
    x = rep(g$w * dh[g$i] * dh[g$j], 2),
    dims = c(g$n, g$n)
  )
  n_eig <- min(n_eig, g$n - 2)
  e <- RSpectra::eigs_sym(S, k = n_eig + 1, which = "LA")
  Y <- e$vectors[, order(-e$values), drop = FALSE][, -1, drop = FALSE] * dh
  Z <- scale(Xn)
  Z[!is.finite(Z)] <- 0
  entry <- matrix(0, ncol(Z), ncol(Y), dimnames = list(colnames(Xn), NULL))
  last <- entry
  for (m in seq_len(ncol(Y))) {
    fit <- glmnet::glmnet(Z, Y[, m], alpha = 1, standardize = FALSE, nlambda = 200, lambda.min.ratio = 1e-4)
    B <- as.matrix(fit$beta)
    nz <- B != 0
    first <- apply(nz, 1, function(r) if (any(r)) which(r)[1] else NA_integer_)
    entry[, m] <- ifelse(is.na(first), 0, fit$lambda[first] / fit$lambda[1])
    last[, m] <- abs(B[, ncol(B)])
  }
  structure(apply(entry, 1, max), tiebreak = apply(last, 1, max), n_eig = ncol(Y))
}

# ---- sparse k-means (Witten & Tibshirani 2010), following sparcl 1.0.4 -------------
# Same steps, defaults and random-number use as sparcl::KMeansSparseCluster and
# KMeansSparseCluster.permute; only the nearest-centre computation differs
# (bouts x K instead of a full bouts x bouts distance matrix).
.skm_wcss <- function(x, Cs) {
  wcss <- numeric(ncol(x))
  for (k in unique(Cs)) {
    w <- Cs == k
    if (sum(w) > 1) {
      wcss <- wcss +
        colSums(scale(x[w, , drop = FALSE], center = TRUE, scale = FALSE)^2)
    }
  }
  bcss <- colSums(scale(x, center = TRUE, scale = FALSE)^2) - wcss
  list(wcss.perfeature = wcss, bcss.perfeature = bcss)
}
.skm_soft <- function(x, d) sign(x) * pmax(0, abs(x) - d)
.skm_l2n <- function(v) sqrt(sum(v^2))
.skm_binary_search <- function(argu, sumabs) {
  if (.skm_l2n(argu) == 0 || sum(abs(argu / .skm_l2n(argu))) <= sumabs) {
    return(0)
  }
  lam1 <- 0
  lam2 <- max(abs(argu)) - 1e-5
  iter <- 1
  while (iter <= 15 && (lam2 - lam1) > 1e-4) {
    su <- .skm_soft(argu, (lam1 + lam2) / 2)
    if (sum(abs(su / .skm_l2n(su))) < sumabs) {
      lam2 <- (lam1 + lam2) / 2
    } else {
      lam1 <- (lam1 + lam2) / 2
    }
    iter <- iter + 1
  }
  (lam1 + lam2) / 2
}
.skm_update_ws <- function(x, Cs, l1bound) {
  wcss <- .skm_wcss(x, Cs)$wcss.perfeature
  tss <- .skm_wcss(x, rep(1, nrow(x)))$wcss.perfeature
  lam <- .skm_binary_search(-wcss + tss, l1bound)
  ws <- .skm_soft(-wcss + tss, lam)
  ws / .skm_l2n(ws)
}
.skm_update_cs <- function(x, K, ws, Cs) {
  x <- x[, ws != 0, drop = FALSE]
  z <- sweep(x, 2, sqrt(ws[ws != 0]), "*")
  mus <- NULL
  if (!is.null(Cs)) {
    for (k in unique(Cs)) {
      if (sum(Cs == k) > 1) {
        mus <- rbind(mus, colMeans(z[Cs == k, , drop = FALSE]))
      }
      if (sum(Cs == k) == 1) mus <- rbind(mus, z[Cs == k, ])
    }
  }
  if (is.null(mus)) {
    return(stats::kmeans(z, centers = K, nstart = 10)$cluster)
  }
  d2 <- vapply(
    seq_len(nrow(mus)),
    function(c) rowSums(sweep(z, 2, mus[c, ])^2),
    numeric(nrow(z))
  )
  nearest <- if (is.matrix(d2)) max.col(-d2, ties.method = "first") else 1L
  km <- if (length(unique(nearest)) == K) {
    stats::kmeans(z, centers = mus)
  } else {
    stats::kmeans(z, centers = K, nstart = 10)
  }
  km$cluster
}
.sparse_kmeans <- function(x, K, wbounds = NULL, nstart = 20, maxiter = 6) {
  if (is.null(wbounds)) {
    wbounds <- seq(1.1, sqrt(ncol(x)), len = 20)
  }
  if (min(wbounds) <= 1) {
    rlang::abort("Sparse k-means: wbounds must be > 1.")
  }
  Cs <- stats::kmeans(x, centers = K, nstart = nstart)$cluster
  out <- list()
  for (i in seq_along(wbounds)) {
    ws <- rep(1 / sqrt(ncol(x)), ncol(x))
    ws.old <- stats::rnorm(ncol(x))
    niter <- 0
    while (
      (sum(abs(ws - ws.old)) / sum(abs(ws.old))) > 1e-4 && niter < maxiter
    ) {
      niter <- niter + 1
      ws.old <- ws
      if (niter > 1) {
        Cs <- .skm_update_cs(x, K, ws, Cs)
      }
      ws <- .skm_update_ws(x, Cs, wbounds[i])
    }
    out[[i]] <- list(ws = ws, Cs = Cs, wbound = wbounds[i])
  }
  out
}
.sparse_kmeans_permute <- function(
  x,
  K,
  nperms = 25,
  wbounds = NULL,
  nvals = 10
) {
  if (is.null(wbounds)) {
    wbounds <- exp(seq(log(1.2), log(sqrt(ncol(x)) * 0.9), len = nvals))
  }
  permx <- lapply(seq_len(nperms), function(i) apply(x, 2, sample))
  out <- .sparse_kmeans(x, K, wbounds)
  tots <- vapply(
    out,
    function(o) sum(o$ws * .skm_wcss(x, o$Cs)$bcss.perfeature),
    numeric(1)
  )
  permtots <- vapply(
    permx,
    function(px) {
      po <- .sparse_kmeans(px, K, wbounds)
      vapply(
        po,
        function(o) sum(o$ws * .skm_wcss(px, o$Cs)$bcss.perfeature),
        numeric(1)
      )
    },
    numeric(length(wbounds))
  )
  permtots <- matrix(permtots, nrow = length(wbounds))
  gaps <- log(tots) - rowMeans(log(permtots))
  sdgaps <- apply(log(permtots), 1, stats::sd)
  imax <- which.max(gaps)
  list(
    tots = tots,
    permtots = permtots,
    gaps = gaps,
    sdgaps = sdgaps,
    wbounds = wbounds,
    nnonzerows = vapply(out, function(o) sum(o$ws != 0), numeric(1)),
    bestw = wbounds[imax], # sparcl: largest gap
    # Witten & Tibshirani 2010 alternative: smallest bound whose gap is within
    # one sd of log(O*(s)) of the largest gap -> sparser, nearly as good
    onese_w = wbounds[min(which(gaps >= gaps[imax] - sdgaps))]
  )
}

# Assign individuals to folds with roughly equal numbers of bouts.
.id_folds <- function(ids, n_folds) {
  u <- unique(ids)
  if (length(u) < 2) {
    return(NULL)
  }
  nf <- min(n_folds, length(u))
  sz <- table(ids)[u]
  ord <- u[order(-as.numeric(sz), stats::runif(length(u)))]
  load <- numeric(nf)
  f_of <- stats::setNames(integer(length(u)), ord)
  for (x in ord) {
    b <- which.min(load)
    f_of[x] <- b
    load[b] <- load[b] + sz[[x]]
  }
  unname(f_of[ids])
}

# Cluster the training rows, assign the test rows to the nearest centre, and
# compare with clustering the test rows directly (adjusted Rand index).
.transfer_ari <- function(X, test, k, nstart = 10) {
  tr <- X[!test, , drop = FALSE]
  te <- X[test, , drop = FALSE]
  if (nrow(te) <= k || nrow(tr) <= k) {
    return(NA_real_)
  }
  km_tr <- tryCatch(
    suppressWarnings(stats::kmeans(tr, k, nstart = nstart, iter.max = 50)),
    error = function(e) NULL
  )
  km_te <- tryCatch(
    suppressWarnings(stats::kmeans(te, k, nstart = nstart, iter.max = 50)),
    error = function(e) NULL
  )
  if (is.null(km_tr) || is.null(km_te)) {
    return(NA_real_)
  }
  cen <- km_tr$centers
  d <- vapply(
    seq_len(nrow(cen)),
    function(c) rowSums(sweep(te, 2, cen[c, ])^2),
    numeric(nrow(te))
  )
  pred <- if (is.matrix(d)) max.col(-d, ties.method = "first") else which.min(d)
  .ari(pred, km_te$cluster)
}

.ari <- function(a, b) {
  tab <- table(a, b)
  ch2 <- function(x) sum(x * (x - 1) / 2)
  s_ij <- ch2(tab)
  s_a <- ch2(rowSums(tab))
  s_b <- ch2(colSums(tab))
  nn <- ch2(sum(tab))
  expct <- s_a * s_b / nn
  mx <- (s_a + s_b) / 2
  if (mx == expct) {
    return(NA_real_)
  }
  (s_ij - expct) / (mx - expct)
}

.label_scores <- function(x, L) {
  ok <- !is.na(x)
  x <- x[ok]
  L <- L[ok]
  if (length(unique(L)) < 2) {
    return(c(fisher = NA_real_, kw_epsilon2 = NA_real_))
  }
  mu <- mean(x)
  grp <- split(x, L)
  num <- sum(vapply(grp, function(g) length(g) * (mean(g) - mu)^2, numeric(1)))
  den <- sum(vapply(
    grp,
    function(g) if (length(g) > 1) length(g) * stats::var(g) else 0,
    numeric(1)
  )) # as Rdimtools::do.fscore
  H <- suppressWarnings(unname(stats::kruskal.test(x, factor(L))$statistic))
  nn <- length(x)
  c(
    fisher = if (den > 0) num / den else NA_real_,
    kw_epsilon2 = H * (nn + 1) / (nn^2 - 1)
  )
}

# .separability() (max(AUC, 1 - AUC)) is in utils_shared.R

# =============================================================================
# Plumbing
# =============================================================================

# Feature columns: exactly two "__" in the name; `feature_set` via the
# feature_info attribute (fallback: first part of the name).
.screen_cols <- function(data, feature_set, cols) {
  nms <- names(data)
  feat <- nms[lengths(regmatches(nms, gregexpr("__", nms, fixed = TRUE))) == 2]
  if (!length(feat)) {
    rlang::abort(
      "No `<family>__<stream>__<feature>` columns: is `data` the output of calc_features()?"
    )
  }
  if (!is.null(feature_set) && !is.null(cols)) {
    rlang::abort("Give either `feature_set` or `cols`, not both.")
  }
  if (!is.null(cols)) {
    bad <- setdiff(cols, feat)
    if (length(bad)) {
      rlang::abort(paste0(
        "`cols` not among feature columns: ",
        paste(bad, collapse = ", ")
      ))
    }
    return(cols)
  }
  if (!is.null(feature_set)) {
    info <- attr(data, "feature_info", exact = TRUE)
    member <- if (!is.null(info)) {
      unique(info[info$column %in% feat, c("column", "feature_set")])
    } else {
      tibble::tibble(column = feat, feature_set = sub("__.*", "", feat))
    }
    bad <- setdiff(feature_set, member$feature_set)
    if (length(bad)) {
      rlang::abort(c(
        paste0("`feature_set` not in `data`: ", paste(bad, collapse = ", ")),
        i = paste0(
          "Available: ",
          paste(unique(member$feature_set), collapse = ", ")
        )
      ))
    }
    keep <- unique(member$column[member$feature_set %in% feature_set])
    return(feat[feat %in% keep])
  }
  feat
}

.sample_by_id <- function(df, id_col, max_bouts) {
  ids <- as.character(df[[id_col]])
  per <- split(seq_len(nrow(df)), ids)
  cap <- max(1, floor(max_bouts / length(per)))
  rows <- unlist(lapply(per, function(r) {
    if (length(r) > cap) sample(r, cap) else r
  }))
  df[sort(rows), ]
}

.quiet <- function(expr) {
  out <- NULL
  utils::capture.output(out <- suppressWarnings(suppressMessages(expr)))
  out
}

.screen_summary <- function(scores, red, feat, unusable, data) {
  parts <- strsplit(feat, "__", fixed = TRUE)
  base <- tibble::tibble(
    feature = feat,
    family = vapply(parts, `[`, character(1), 1),
    stream = vapply(parts, `[`, character(1), 2),
    name = vapply(parts, `[`, character(1), 3)
  )
  info <- attr(data, "feature_info", exact = TRUE)
  if (!is.null(info)) {
    sets <- info |>
      dplyr::summarise(
        feature_sets = paste(unique(.data$feature_set), collapse = ", "),
        .by = "column"
      )
    base$feature_sets <- sets$feature_sets[match(base$feature, sets$column)]
  }
  base$usable <- !base$feature %in% unusable
  base <- dplyr::left_join(
    base,
    red[c(
      "feature",
      "group",
      "group_size",
      "is_representative",
      "representative"
    )],
    by = "feature"
  )

  kfree <- scores[is.na(scores$k), ]
  wide <- tidyr::pivot_wider(
    kfree[c("feature", "criterion", "value")],
    names_from = "criterion",
    values_from = "value"
  )
  base <- dplyr::left_join(base, wide, by = "feature")

  kdep <- scores[!is.na(scores$k), ]
  if (nrow(kdep)) {
    kd <- kdep |>
      dplyr::summarise(
        sparse_weight_median = if (any(.data$criterion == "sparse_weight")) {
          stats::median(
            .data$value[.data$criterion == "sparse_weight"],
            na.rm = TRUE
          )
        } else {
          NA_real_
        },
        sparse_selected_prop = if (any(.data$criterion == "sparse_weight")) {
          mean(
            .data$value[.data$criterion == "sparse_weight"] > 0,
            na.rm = TRUE
          )
        } else {
          NA_real_
        },
        stability_median = if (any(.data$criterion == "stability")) {
          stats::median(
            .data$value[.data$criterion == "stability"],
            na.rm = TRUE
          )
        } else {
          NA_real_
        },
        stability_min = if (any(.data$criterion == "stability")) {
          suppressWarnings(min(
            .data$value[.data$criterion == "stability"],
            na.rm = TRUE
          ))
        } else {
          NA_real_
        },
        .by = "feature"
      )
    kd$stability_min[!is.finite(kd$stability_min)] <- NA
    base <- dplyr::left_join(base, kd, by = "feature")
  }
  base
}

#' @export
print.feature_screen <- function(x, ...) {
  s <- x$settings
  cat(
    "<feature_screen>",
    nrow(x$summary),
    "features,",
    format(s$n_bouts, big.mark = ","),
    "bouts,",
    s$n_individuals,
    "individuals\n"
  )
  cat(
    "  Redundancy groups (|rho| >=",
    s$cor_threshold,
    "):",
    length(unique(stats::na.omit(x$groups$group))),
    "\n"
  )
  cat(
    "  K tested:",
    paste(range(s$k), collapse = "-"),
    " | labelled scores:",
    if (is.na(s$n_labels)) "no" else paste(s$n_labels, "behaviours"),
    "\n"
  )
  if (!is.null(x$stability)) {
    near <- x$stability$k[x$stability$near_max %in% TRUE]
    cat(
      "  Stable K (within",
      s$stable_tol,
      "of max stability):",
      paste(near, collapse = ", "),
      "-> largest stable K =",
      max(near),
      "\n"
    )
  }
  if (!is.null(x$k_rules)) {
    kr <- x$k_rules[!is.na(x$k_rules$k), ]
    cat(
      "  K picked by each label-free rule:",
      paste0(kr$rule, " = ", kr$k, collapse = ", "),
      "\n"
    )
    if (any(kr$rule == "gap" & kr$k == 1)) {
      cat(
        "    The gap statistic finds no cluster structure beyond a single group (K = 1).\n"
      )
    }
  }
  if (!is.null(x$cluster_agreement)) {
    ca <- x$cluster_agreement
    cat(
      "  Agreement of k-means clusters with labels (ARI): best at K =",
      ca$k[which.max(ca$ari_labels)],
      paste0("(", round(max(ca$ari_labels, na.rm = TRUE), 2), ")"),
      "\n"
    )
  }
  if (!is.null(x$sparse) && nrow(x$sparse)) {
    cat(
      "  Sparse k-means: L1 bound",
      round(s$sparse_wbound, 2),
      paste0("(", s$sparse_rule, ");"),
      "features kept per K:",
      paste(range(x$sparse$n_selected), collapse = "-"),
      "of",
      x$sparse$n_features[1],
      "\n"
    )
  }
  cat(
    "  Tables: $summary, $scores, $pairs, $groups, $stability, $k_choice, $k_rules, $sparse, $clusters\n"
  )
  cat("  plot(x, 'stability' | 'k' | 'pairs' | 'redundancy' | 'clusters')\n")
  invisible(x)
}

#' Plot a feature_screen
#'
#' @param x    A feature_screen.
#' @param type "stability" (set-level stability against K, plus agreement with
#'             labels if available), "k" (every K rule against K, with the K
#'             each picks), "pairs" (feature x behaviour-pair
#'             separability heatmap, labelled data), "redundancy" (group sizes)
#'             or "clusters" (labels x k-means clusters at one K).
#' @param top  For "pairs": number of features shown (highest median
#'             separability).
#' @param reps_only For "pairs": show redundancy representatives only (default),
#'             labelled with the number of features they stand for, so the rows
#'             are distinct signals rather than copies of the same one.
#' @param k    For "clusters": the K to show. Default: the largest stable K
#'             (or the number of labels if stability was not computed).
#' @param ...  Unused.
plot.feature_screen <- function(
  x,
  type = c("stability", "k", "pairs", "redundancy", "clusters"),
  top = 25,
  reps_only = TRUE,
  k = NULL,
  ...
) {
  type <- match.arg(type)
  if (type == "k") {
    if (is.null(x$k_choice)) {
      rlang::abort("No $k_choice in this object; rerun screen_features().")
    }
    return(.plot_k_choice(x$k_choice, x$k_rules, x$settings$stable_tol))
  }
  th <- ggplot2::theme_bw() +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
  if (type == "stability") {
    if (is.null(x$stability)) {
      rlang::abort("No stability results (fewer than 2 individuals).")
    }
    st <- x$stability
    top <- max(st$stability, na.rm = TRUE)
    has_lab <- "ari_labels" %in% names(st)
    long <- tibble::tibble(
      k = st$k,
      value = st$stability,
      sd = st$sd,
      what = "Stability across individuals (label-free)"
    )
    if (has_lab) {
      long <- dplyr::bind_rows(
        long,
        tibble::tibble(
          k = st$k,
          value = st$ari_labels,
          sd = NA_real_,
          what = "Agreement with labels (uses labels)"
        )
      )
    }
    long$what <- factor(long$what, levels = unique(long$what))
    p <- ggplot2::ggplot(
      long,
      ggplot2::aes(
        .data$k,
        .data$value,
        colour = .data$what,
        linetype = .data$what
      )
    ) +
      ggplot2::annotate(
        "rect",
        xmin = -Inf,
        xmax = Inf,
        ymin = top - x$settings$stable_tol,
        ymax = top,
        fill = "#0072B2",
        alpha = 0.08
      ) +
      ggplot2::geom_errorbar(
        data = long[!is.na(long$sd), ],
        ggplot2::aes(
          ymin = .data$value - .data$sd,
          ymax = .data$value + .data$sd
        ),
        width = 0.15,
        colour = "grey60",
        linetype = "solid"
      ) +
      ggplot2::geom_line() +
      ggplot2::geom_point(size = 2) +
      ggplot2::scale_colour_manual(
        values = c("#0072B2", "#D55E00"),
        name = NULL
      ) +
      ggplot2::scale_linetype_manual(
        values = c("solid", "dashed"),
        name = NULL
      ) +
      ggplot2::scale_x_continuous(breaks = x$settings$k) +
      ggplot2::labs(
        x = "Number of clusters (K)",
        y = "Adjusted Rand index",
        title = "Which numbers of clusters reproduce across individuals?",
        subtitle = paste0(
          "Mean +/- sd over individual folds. Shaded band: within ",
          x$settings$stable_tol,
          " of the maximum stability.\nRead the largest K inside the band, not the peak."
        )
      ) +
      th +
      ggplot2::theme(legend.position = "bottom")
    if (!is.na(x$settings$n_labels)) {
      p <- p +
        ggplot2::geom_vline(
          xintercept = x$settings$n_labels,
          linetype = "dotted"
        ) +
        ggplot2::annotate(
          "text",
          x = x$settings$n_labels,
          y = max(long$value, na.rm = TRUE),
          label = " labelled behaviours",
          hjust = 0,
          vjust = 1,
          size = 3.2
        )
    }
    return(p)
  }
  if (type == "pairs") {
    if (is.null(x$pairs)) {
      rlang::abort(
        "No labelled results: `label_col` absent or too few labelled bouts."
      )
    }
    cand <- x$summary |> dplyr::filter(!is.na(.data$pair_sep_median))
    if (reps_only) {
      cand <- dplyr::filter(cand, .data$is_representative %in% TRUE)
    }
    keep <- cand |>
      dplyr::arrange(dplyr::desc(.data$pair_sep_median)) |>
      utils::head(top)
    lab <- if (reps_only) {
      ifelse(
        keep$group_size > 1,
        paste0(keep$feature, " (+", keep$group_size - 1, ")"),
        keep$feature
      )
    } else {
      keep$feature
    }
    d <- x$pairs |>
      dplyr::filter(.data$feature %in% keep$feature) |>
      dplyr::mutate(
        pair = paste(.data$label_a, "vs", .data$label_b),
        feature = factor(
          lab[match(.data$feature, keep$feature)],
          levels = rev(lab)
        )
      )
    sub <- paste0(
      "Top ",
      nrow(keep),
      if (reps_only) " redundancy representatives" else " features",
      " by median separability (0.5 = none, 1 = perfect)",
      if (reps_only) {
        "\n(+n) = number of other features with |rho| >= threshold that it stands for"
      } else {
        ""
      }
    )
    return(
      ggplot2::ggplot(
        d,
        ggplot2::aes(.data$pair, .data$feature, fill = .data$separability)
      ) +
        ggplot2::geom_tile(colour = "white") +
        ggplot2::scale_fill_viridis_c(
          limits = c(0.5, 1),
          name = "Separability"
        ) +
        ggplot2::labs(
          x = NULL,
          y = NULL,
          title = "Which features separate which behaviours?",
          subtitle = sub
        ) +
        th +
        ggplot2::theme(
          axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
        )
    )
  }
  if (type == "clusters") {
    if (is.null(x$clusters)) {
      rlang::abort("No cluster x label table (needs labels).")
    }
    if (is.null(k)) {
      k <- if (!is.null(x$stability)) {
        max(x$stability$k[x$stability$near_max %in% TRUE])
      } else {
        x$settings$n_labels
      }
    }
    if (!k %in% x$clusters$k) {
      rlang::abort(paste0("K = ", k, " was not tested."))
    }
    d <- x$clusters |>
      dplyr::filter(.data$k == !!k) |>
      dplyr::mutate(share = .data$n / sum(.data$n), .by = "label")
    # order clusters by the label they hold most of, so the diagonal reads well
    lab_order <- sort(unique(d$label))
    dom <- d |>
      dplyr::slice_max(.data$share, n = 1, with_ties = FALSE, by = "cluster")
    cl_order <- dom$cluster[order(match(dom$label, lab_order), -dom$share)]
    d$cluster <- factor(d$cluster, levels = cl_order)
    d$label <- factor(d$label, levels = rev(lab_order))
    ari <- if (!is.null(x$cluster_agreement)) {
      x$cluster_agreement$ari_labels[x$cluster_agreement$k == k]
    } else {
      NA
    }
    return(
      ggplot2::ggplot(
        d,
        ggplot2::aes(.data$cluster, .data$label, fill = .data$share)
      ) +
        ggplot2::geom_tile(colour = "white") +
        ggplot2::geom_text(
          ggplot2::aes(label = .data$n, colour = .data$share > 0.5),
          size = 3,
          show.legend = FALSE
        ) +
        ggplot2::scale_colour_manual(
          values = c(`TRUE` = "black", `FALSE` = "white")
        ) +
        ggplot2::scale_fill_viridis_c(
          limits = c(0, 1),
          name = "Share of\nbehaviour"
        ) +
        ggplot2::labs(
          x = "k-means cluster",
          y = NULL,
          title = "Which behaviours end up in the same cluster?",
          subtitle = paste0(
            "k-means on all redundancy representatives, K = ",
            k,
            if (!is.na(ari)) {
              paste0(" (ARI with labels = ", round(ari, 2), ")")
            } else {
              ""
            },
            ".\nNumbers = bouts; colour = share of each behaviour's bouts (rows sum to 1)."
          )
        ) +
        th
    )
  }
  g <- x$groups |>
    dplyr::filter(.data$group_size > 1) |>
    dplyr::distinct(.data$group, .data$group_size, .data$representative)
  if (!nrow(g)) {
    rlang::abort("No redundant features at this threshold.")
  }
  ggplot2::ggplot(
    g,
    ggplot2::aes(
      stats::reorder(.data$representative, .data$group_size),
      .data$group_size
    )
  ) +
    ggplot2::geom_col(fill = "grey40") +
    ggplot2::coord_flip() +
    ggplot2::labs(
      x = "Group representative",
      y = "Features in group",
      title = paste0(
        "Redundant feature groups (|Spearman rho| >= ",
        x$settings$cor_threshold,
        ")"
      )
    ) +
    th
}

# =============================================================================
# Join clusters back onto the data
# =============================================================================

#' Add the k-means clusters from screen_features() to a tsibble or feature table
#'
#' Joins the cluster of every bout at one K (from `scr$assignments`) onto
#' `data`, so it can be used like any label column, e.g. in plot_signal()
#' (`label_col = "cluster_k5"` or `shade_by = "cluster_k5"`).
#'
#' @param data A tsibble (one row per sample) or the calc_features() table
#'             (one row per bout).
#' @param scr  A feature_screen from screen_features().
#' @param k    The number of clusters. Default: the largest stable K.
#' @param name Name of the new column. Default "cluster_k<k>".
#' @param by   Columns identifying a bout. Default: the tsibble's key columns
#'             (e.g. id, bout); give it explicitly for a plain table.
#' @return `data` with one extra factor column (levels "1".."k"); bouts that
#'   were not screened (e.g. dropped by max_bouts) get NA.
#' @examples
#' vult_cl <- add_clusters(vultures_tsbl, scr_vf, k = 5)
#' plot_signal(vult_cl, c(acc_x, acc_y, acc_z), mode = "behaviours",
#'             id = "202385", shade_by = "cluster_k5", fs = 20)
add_clusters <- function(data, scr, k = NULL, name = NULL, by = NULL) {
  if (!inherits(scr, c("feature_screen", "bout_clusters"))) {
    rlang::abort(
      "`scr` must be the output of screen_features() or cluster_bouts()."
    )
  }
  a <- scr$assignments
  if (is.null(a)) {
    rlang::abort(
      "`scr` has no $assignments: rerun screen_features() with the current version."
    )
  }
  if (is.null(k) && inherits(scr, "bout_clusters")) {
    k <- .default_k(scr)
    rlang::inform(paste0(
      "Using K = ",
      k,
      " (k_rule = \"",
      scr$settings$k_rule,
      "\")."
    ))
  }
  if (is.null(k)) {
    if (is.null(scr$stability)) {
      rlang::abort("No stability results to pick K from; give `k`.")
    }
    k <- max(scr$stability$k[scr$stability$near_max %in% TRUE])
    rlang::inform(paste0("Using the largest stable K = ", k, "."))
  }
  kc <- paste0("k", k)
  if (!kc %in% names(a)) {
    rlang::abort(paste0(
      "K = ",
      k,
      " was not tested (K tested: ",
      paste(range(scr$settings$k), collapse = "-"),
      ")."
    ))
  }
  name <- name %||% paste0("cluster_k", k)
  if (name %in% names(data)) {
    rlang::abort(paste0(
      "`data` already has a column `",
      name,
      "`; choose another `name`."
    ))
  }
  if (is.null(by)) {
    if (!tsibble::is_tsibble(data)) {
      rlang::abort(
        "`data` is not a tsibble: give the bout columns in `by`, e.g. by = c(\"id\", \"bout\")."
      )
    }
    by <- tsibble::key_vars(data)
  }
  miss <- setdiff(by, names(a))
  if (length(miss)) {
    rlang::abort(c(
      paste0(
        "`scr$assignments` lacks column(s) ",
        paste(miss, collapse = ", "),
        "."
      ),
      i = "Rerun screen_features() with the current version, on a table that keeps them."
    ))
  }
  miss <- setdiff(by, names(data))
  if (length(miss)) {
    rlang::abort(paste0(
      "`data` lacks column(s) ",
      paste(miss, collapse = ", "),
      "."
    ))
  }

  lut <- a[c(by, kc)]
  # match each join column's type to `data` (factor / character / numeric)
  for (b in by) {
    v <- data[[b]]
    lut[[b]] <- if (is.factor(v)) {
      factor(as.character(lut[[b]]), levels = levels(v))
    } else if (is.character(v)) {
      as.character(lut[[b]])
    } else if (is.numeric(v)) {
      as.numeric(as.character(lut[[b]]))
    } else {
      lut[[b]]
    }
  }
  if (anyDuplicated(lut[by])) {
    rlang::abort("`by` does not identify single bouts in the screened data.")
  }
  lut[[name]] <- factor(lut[[kc]], levels = seq_len(k))
  lut[[kc]] <- NULL
  out <- dplyr::left_join(data, lut, by = by)
  n_bouts <- nrow(dplyr::distinct(tibble::as_tibble(out)[by]))
  n_na <- nrow(dplyr::distinct(tibble::as_tibble(out)[is.na(out[[name]]), by]))
  rlang::inform(paste0(
    "Added `",
    name,
    "` (K = ",
    k,
    "): ",
    format(n_bouts - n_na, big.mark = ","),
    " of ",
    format(n_bouts, big.mark = ","),
    " bouts have a cluster",
    if (n_na) {
      " (the rest were not screened, e.g. max_bouts, and are NA)."
    } else {
      "."
    }
  ))
  out
}


# =============================================================================
# Look at feature distributions (to check the multimodality scores by eye)
# =============================================================================

#' Histograms of features, annotated with their screening scores
#'
#' One panel per feature: histogram (optionally stacked by a column such as
#' the behaviour label or a cluster), a density curve, and in the panel title
#' the multimodality scores from screen_features(). Use it to see what a
#' dip_stat / dip_p actually looks like, and where the dip test and your eye
#' disagree.
#'
#' Reading the dip test: dip_stat (0 to 0.25) is how far the distribution is
#' from the closest single-peaked one; dip_p < 0.05 is evidence of more than
#' one peak. With thousands of bouts dip_p is tiny for barely visible bumps,
#' so look at dip_stat too: below ~0.01 is a small bump, above ~0.02-0.03
#' usually shows as separate peaks.
#'
#' @param data     calc_features() output (one row per bout).
#' @param features Feature column names. If NULL, the `top` features by `by`
#'                 from `scr$summary` (needs `scr`).
#' @param scr      Optional feature_screen: adds its scores to the panel titles
#'                 and its settings (jitter_ties, log_skewed, ...) to
#'                 scale = "tested". Without it, dip_stat / dip_p are computed
#'                 here on the plotted values.
#' @param top,by   With features = NULL: how many features, ranked by which
#'                 `scr$summary` column (dip_p and laplacian ascending, others
#'                 descending). Representatives only.
#' @param fill_by  Optional column to stack the bars by: "label", "attachment",
#'                 a cluster from add_clusters(), ...
#' @param by_id    One panel per individual for ONE feature, each titled with
#'                 that individual's own dip p-value (* = multimodal at 0.05):
#'                 checks within_id_multimodal by eye. Only individuals with at
#'                 least `min_bouts` bouts.
#' @param ids      Optional individual(s) to show (values of `id_col`). With
#'                 by_id = TRUE: one panel for each of these individuals (shown
#'                 even if below `min_bouts`). With by_id = FALSE: the
#'                 distribution pooled over just these individuals (the screen's
#'                 scores in the titles still refer to all bouts, so the titles
#'                 then show dip values computed on the plotted bouts).
#' @param scale    "raw" (default); "log" (log10 x axis; non-positive values
#'                 dropped); "tested" (the values the dip test saw: dithered
#'                 ties, and log scale where log_skewed applied).
#' @param gmm      Overlay the Gaussian mixture components (number chosen by
#'                 ICL, as screen_features(); fitted on the plotted values).
#' @param bins     Histogram bins.
#' @param id_col   Individual column (for by_id).
#' @param min_bouts Minimum bouts for an individual's panel (default: the
#'                 screen's min_bouts_id, else 30).
#' @param seed     Seed for the dithering in scale = "tested".
#' @return A ggplot.
#' @examples
#' plot_feature_dist(vulture_features, c("stat__acc_z__sd", "freq__acc_z__entropy"),
#'                   scr = scr_vf, fill_by = "label")
#' plot_feature_dist(vulture_features, scr = scr_vf, top = 6, by = "dip_stat")
#' plot_feature_dist(vulture_features, "stat__acc_y__mean", scr = scr_vf, by_id = TRUE)
#' plot_feature_dist(vulture_features, "stat__acc_y__mean", scr = scr_vf, by_id = TRUE,
#'                   ids = c("202373", "202385", "3"), fill_by = "label")
#' plot_feature_dist(vulture_features, "stat__acc_y__mean", ids = "202373", fill_by = "label")
#' # where the test and the eye may disagree: "significant" but tiny dips
#' odd <- scr_vf$summary |>
#'   dplyr::filter(is_representative, dip_p < 0.01, dip_stat < 0.01) |>
#'   dplyr::pull(feature)
#' plot_feature_dist(vulture_features, head(odd, 6), scr = scr_vf, gmm = TRUE)
plot_feature_dist <- function(
  data,
  features = NULL,
  scr = NULL,
  top = 6,
  by = "dip_stat",
  fill_by = NULL,
  by_id = FALSE,
  ids = NULL,
  scale = c("raw", "log", "tested"),
  gmm = FALSE,
  bins = 60,
  id_col = "id",
  min_bouts = NULL,
  seed = 1
) {
  scale <- match.arg(scale)
  if (!is.data.frame(data)) {
    rlang::abort("`data` must be the calc_features() output.")
  }
  if (!is.null(scr) && !inherits(scr, "feature_screen")) {
    rlang::abort("`scr` must come from screen_features().")
  }
  sm <- if (is.null(scr)) NULL else scr$summary

  # ---- which features --------------------------------------------------------
  if (is.null(features)) {
    if (is.null(sm)) {
      rlang::abort(
        "Give `features`, or `scr` so the `top` features by `by` can be picked."
      )
    }
    if (!by %in% names(sm) || !is.numeric(sm[[by]])) {
      rlang::abort(paste0(
        "`by` must be a numeric column of scr$summary, e.g. \"dip_stat\", \"dip_p\", \"pair_sep_median\"."
      ))
    }
    cand <- sm[sm$is_representative %in% TRUE & !is.na(sm[[by]]), ]
    asc <- by %in% c("dip_p", "laplacian")
    cand <- cand[order(if (asc) cand[[by]] else -cand[[by]]), ]
    features <- utils::head(cand$feature, top)
    rlang::inform(paste0(
      "Top ",
      length(features),
      " representatives by ",
      by,
      if (asc) " (lowest first)" else " (highest first)",
      "."
    ))
  }
  miss <- setdiff(features, names(data))
  if (length(miss)) {
    rlang::abort(paste0("Not in `data`: ", paste(miss, collapse = ", ")))
  }
  if (by_id && length(features) != 1) {
    rlang::abort(
      "`by_id = TRUE` shows one feature at a time; give a single feature."
    )
  }
  if (by_id && !id_col %in% names(data)) {
    rlang::abort(paste0("No `", id_col, "` column for by_id; set `id_col`."))
  }
  if (!is.null(fill_by) && !fill_by %in% names(data)) {
    rlang::abort(paste0("No column `", fill_by, "` to fill by."))
  }
  if (!is.null(ids)) {
    if (!id_col %in% names(data)) {
      rlang::abort(paste0(
        "No `",
        id_col,
        "` column to pick `ids` from; set `id_col`."
      ))
    }
    ids <- as.character(ids)
    present <- unique(as.character(data[[id_col]]))
    gone <- setdiff(ids, present)
    if (length(gone)) {
      if (length(gone) == length(ids)) {
        rlang::abort(paste0(
          "None of `ids` found in `",
          id_col,
          "`: ",
          paste(gone, collapse = ", ")
        ))
      }
      rlang::inform(paste0(
        "Not found in `",
        id_col,
        "`, skipped: ",
        paste(gone, collapse = ", ")
      ))
    }
    data <- data[as.character(data[[id_col]]) %in% ids, , drop = FALSE]
    # pooled over a subset: the screen's scores describe all bouts, not these
    if (!by_id) sm <- NULL
  }

  # ---- long table of the values to plot -------------------------------------
  st <- if (is.null(scr)) list() else scr$settings
  if (!is.null(seed)) {
    set.seed(seed)
  }
  rows <- lapply(features, function(f) {
    v <- as.numeric(data[[f]])
    g <- if (is.null(fill_by)) NA else as.character(data[[fill_by]])
    idv <- if (by_id) as.character(data[[id_col]]) else NA
    ok <- !is.na(v)
    if (scale == "log") {
      pos <- ok & v > 0
      if (any(ok & !pos)) {
        rlang::inform(paste0(
          f,
          ": ",
          sum(ok & !pos),
          " non-positive value(s) dropped for the log axis."
        ))
      }
      ok <- pos
    }
    v <- v[ok]
    g <- g[ok]
    idv <- idv[ok]
    logged <- FALSE
    if (scale == "tested") {
      tv <- .modality_values(
        v,
        isTRUE(st$log_skewed),
        st$jitter_ties %||% TRUE,
        1
      )
      logged <- isTRUE(attr(tv, "logged"))
      v <- as.numeric(tv)
    }
    tibble::tibble(feature = f, value = v, fill = g, id = idv, logged = logged)
  })
  d <- dplyr::bind_rows(rows)
  if (!nrow(d)) {
    rlang::abort("No non-missing values to plot.")
  }

  # ---- panel titles ------------------------------------------------------------
  fmt <- function(x, dg = 3) ifelse(is.na(x), "NA", sprintf("%.*g", dg, x))
  # "= 0.03" or "< 0.001"
  fmt_p <- function(x) {
    ifelse(
      is.na(x),
      "= NA",
      ifelse(x < 0.001, "< 0.001", paste0("= ", sprintf("%.2g", x)))
    )
  }
  dip_here <- function(v) {
    if (length(unique(v)) < 4) {
      return(c(NA_real_, NA_real_))
    }
    t <- suppressWarnings(diptest::dip.test(v))
    c(unname(t$statistic), t$p.value)
  }
  if (by_id) {
    mb <- min_bouts %||% st$min_bouts_id %||% 30
    nid <- table(d$id)
    keep <- if (is.null(ids)) names(nid)[nid >= mb] else names(nid)
    if (!length(keep)) {
      rlang::abort(paste0(
        "No individual has >= ",
        mb,
        " bouts; lower `min_bouts`."
      ))
    }
    if (length(keep) < length(nid)) {
      rlang::inform(paste0(
        length(nid) - length(keep),
        " individual(s) with < ",
        mb,
        " bouts not shown."
      ))
    }
    d <- d[d$id %in% keep, ]
    # the within-individual test in screen_features() uses dithered values
    pv <- vapply(
      split(d$value, d$id),
      function(v) {
        dip_here(
          if (scale == "tested") {
            v
          } else {
            as.numeric(.modality_values(v, FALSE, TRUE, 1))
          }
        )[2]
      },
      numeric(1)
    )
    lab <- paste0(
      names(pv),
      "  (n = ",
      as.integer(nid[names(pv)]),
      ")\ndip p ",
      fmt_p(pv),
      ifelse(!is.na(pv) & pv < 0.05, " *", "")
    )
    lev <- if (is.null(ids)) {
      lab[order(-as.integer(nid[names(pv)]))]
    } else {
      lab[match(intersect(ids, names(pv)), names(pv))]
    }
    d$panel <- factor(lab[match(d$id, names(pv))], levels = lev)
    s1 <- if (!is.null(sm)) sm[sm$feature == features, ] else NULL
    ttl <- paste0(features, "  -  distribution within each individual")
    sub <- paste0(
      "* = multimodal within that individual (dip p < 0.05).",
      if (!is.null(s1) && nrow(s1)) {
        paste0(
          " Screen: within_id_multimodal = ",
          fmt(s1$within_id_multimodal, 2),
          "."
        )
      } else {
        ""
      }
    )
  } else {
    lab <- vapply(
      features,
      function(f) {
        s1 <- if (!is.null(sm)) sm[sm$feature == f, ] else NULL
        if (!is.null(s1) && nrow(s1)) {
          paste0(
            f,
            "\ndip = ",
            fmt(s1$dip_stat),
            " (p ",
            fmt_p(s1$dip_p),
            ")",
            "  |  GMM ",
            fmt(s1$gmm_components, 1),
            if (!is.null(s1$within_id_multimodal)) {
              paste0("  |  within-ID ", fmt(s1$within_id_multimodal, 2))
            } else {
              ""
            }
          )
        } else {
          dp <- dip_here(d$value[d$feature == f])
          paste0(
            f,
            if (!is.null(ids)) {
              paste0("  [", length(unique(data[[id_col]])), " individual(s)]")
            } else {
              ""
            },
            "\ndip = ",
            fmt(dp[1]),
            " (p ",
            fmt_p(dp[2]),
            ", computed here)"
          )
        }
      },
      character(1)
    )
    d$panel <- factor(lab[match(d$feature, features)], levels = lab)
    ttl <- "Feature distributions"
    sub <- paste0(
      "dip: distance from single-peaked (0-0.25); p < 0.05 = more than one peak.",
      "\nWith thousands of bouts, check dip size, not just p.",
      if (!is.null(sm) && "gmm_components" %in% names(sm)) {
        "\nGMM = mixture components chosen by ICL; within-ID = share of individuals multimodal on their own."
      } else {
        ""
      }
    )
  }
  if (scale == "tested") {
    sub <- paste0(
      sub,
      "\nValues as the dip test saw them: tied values dithered",
      if (any(d$logged)) {
        "; log scale for positive, right-skewed features"
      } else {
        ""
      },
      "."
    )
  }

  # ---- plot ------------------------------------------------------------------
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$value))
  if (is.null(fill_by)) {
    p <- p + ggplot2::geom_histogram(bins = bins, fill = "grey70", colour = NA)
  } else {
    d$fill <- factor(d$fill)
    nlev <- nlevels(d$fill)
    p <- ggplot2::ggplot(d, ggplot2::aes(.data$value)) +
      ggplot2::geom_histogram(
        ggplot2::aes(fill = .data$fill),
        bins = bins,
        colour = NA,
        position = "stack"
      ) +
      (if (nlev <= 8) {
        ggplot2::scale_fill_brewer(
          palette = "Dark2",
          name = fill_by,
          na.value = "grey80"
        )
      } else {
        ggplot2::scale_fill_viridis_d(name = fill_by, na.value = "grey80")
      })
  }
  # density scaled to counts per panel (bin width differs per panel)
  dens <- dplyr::bind_rows(lapply(split(d, d$panel, drop = TRUE), function(x) {
    v <- if (scale == "log") log10(x$value) else x$value
    if (length(unique(v)) < 2) {
      return(NULL)
    }
    bw <- diff(range(v)) / bins
    de <- stats::density(v, n = 256, adjust = 0.6)
    tibble::tibble(
      panel = x$panel[1],
      value = if (scale == "log") 10^de$x else de$x,
      y = de$y * length(v) * bw
    )
  }))
  if (nrow(dens)) {
    p <- p +
      ggplot2::geom_line(
        data = dens,
        ggplot2::aes(.data$value, .data$y),
        linewidth = 0.6,
        colour = "black"
      )
  }
  if (gmm) {
    gmm_failed <- character()
    comp <- dplyr::bind_rows(lapply(
      split(d, d$panel, drop = TRUE),
      function(x) {
        v <- if (scale == "log") log10(x$value) else x$value
        G <- NULL
        if (!by_id && !is.null(sm)) {
          G <- sm$gmm_components[sm$feature == x$feature[1]]
        }
        # tied values (integer lags, FFT bins) make mixture fits degenerate: fit on
        # dithered values, as screen_features() does
        vf <- as.numeric(.modality_values(v, FALSE, TRUE, 1))
        if (!length(G) || is.na(G)) {
          G <- .gmm_components(vf)
        }
        if (is.na(G)) {
          return(NULL)
        }
        fit <- tryCatch(
          .quiet({
            b <- mclust::mclustBIC(vf, G = G, modelNames = "V", verbose = FALSE)
            if (all(is.na(b))) {
              NULL
            } else {
              mclust::summaryMclustBIC(b, vf, G = G, modelNames = "V")
            }
          }),
          error = function(e) NULL
        )
        sig <- fit$parameters$variance$sigmasq
        if (is.null(fit) || is.null(sig) || is.null(fit$parameters$mean)) {
          gmm_failed <<- c(gmm_failed, as.character(x$feature[1]))
          return(NULL)
        }
        G <- length(fit$parameters$mean)
        pr <- fit$parameters$pro %||% 1
        mu <- fit$parameters$mean
        sdv <- sqrt(rep_len(sig, G))
        bw <- diff(range(v)) / bins
        xs <- seq(min(v), max(v), length.out = 256)
        # a very narrow component can peak far above any bar: cap at the tallest bar
        top_bar <- max(
          graphics::hist(
            v,
            breaks = seq(
              min(v),
              max(v) + 1e-9 * (1 + abs(max(v))),
              length.out = bins + 1
            ),
            plot = FALSE
          )$counts
        )
        dplyr::bind_rows(lapply(seq_len(G), function(j) {
          tibble::tibble(
            panel = x$panel[1],
            comp = paste0("component ", j),
            value = if (scale == "log") 10^xs else xs,
            y = pmin(
              pr[j] * stats::dnorm(xs, mu[j], sdv[j]) * length(v) * bw,
              1.1 * top_bar
            )
          )
        }))
      }
    ))
    if (nrow(comp)) {
      p <- p +
        ggplot2::geom_line(
          data = comp,
          ggplot2::aes(.data$value, .data$y, group = .data$comp),
          linetype = "dashed",
          colour = "#D55E00",
          linewidth = 0.5
        )
      sub <- paste0(sub, "\nDashed: fitted mixture components.")
    }
    if (length(gmm_failed)) {
      rlang::inform(paste0(
        "No mixture fit for: ",
        paste(unique(gmm_failed), collapse = ", "),
        " (too few distinct values); histogram shown without components."
      ))
    }
  }
  if (scale == "log") {
    p <- p + ggplot2::scale_x_log10()
  }
  p +
    ggplot2::facet_wrap(~panel, scales = "free") +
    ggplot2::labs(
      x = if (scale == "log") "value (log scale)" else "value",
      y = "bouts",
      title = ttl,
      subtitle = sub
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "bottom",
      strip.text = ggplot2::element_text(size = 8),
      plot.subtitle = ggplot2::element_text(size = 9)
    )
}
