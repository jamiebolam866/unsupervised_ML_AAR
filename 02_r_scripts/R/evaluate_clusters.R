# evaluate_clusters.R -----------------------------------------------------------
# Pipeline stage 5: score clusters. THE ONLY STAGE THAT READS LABELS, and only
# to judge the methods, never to tune them.
#
#   window_labels(tsbl)        majority label and purity per bout, for windows
#                              cut without regard to labels (wild-like)
#   evaluate_clusters(cl)      score table: one row per K, label-free and
#                              label-based scores, plus the K each rule picked
#                              and what that choice cost against the K the
#                              labels would have picked
#   rf_ceiling(data, features) supervised random forest on the same features,
#                              leave-individuals-out: how much of the labelled
#                              signal is recoverable at all
#
# Label-based scores (per K)
#   ari           Adjusted Rand index, clusters vs labels (0 = chance, 1 = same
#                 partition). Penalises splitting a behaviour over clusters.
#   nmi           Normalised mutual information (sqrt normalisation).
#   homogeneity   Each cluster holds one behaviour (1 = pure clusters).
#   completeness  Each behaviour sits in one cluster (1 = not split).
#   v_measure     Harmonic mean of the two (Rosenberg & Hirschberg 2007).
#   macro_f1      After naming each cluster by its majority behaviour (what a
#                 biologist would do, here with perfect knowledge, so it is
#                 OPTIMISTIC): F1 per behaviour, averaged with equal weight.
#                 A behaviour that is no cluster's majority scores 0.
#   n_found       How many behaviours are the majority of at least one cluster.
# These reward different things: over-clustering lowers ARI and completeness
# but can raise macro_f1 (small clusters can be named after rare behaviours).
#
# Label-free scores carried over from cluster_bouts(): stability, gap, ch, db,
# silhouette, id_dependence; plus, with `order_cols`, persistence = share of
# consecutive windows (same individual and run) in the same cluster, against
# the share expected by chance from the cluster sizes. Real behaviour lasts
# several windows, so persistence well above chance is a sign of biological
# sense; clusters that flicker are suspect.

#' Majority label and its purity for each bout
#'
#' For windows cut without regard to labels (e.g. cats_unlab_tsbl with the
#' hidden per-sample label kept): one row per bout with the most common label
#' and the share of samples carrying it. Samples with NA labels count as
#' "unlabelled"; a bout whose majority is unlabelled gets label NA.
#'
#' @param tsbl      Per-sample tsibble with a per-sample label column.
#' @param label_col That column.
#' @param id_col,bout_col Bout keys.
window_labels <- function(tsbl, label_col = "label_hidden", id_col = "id", bout_col = "bout") {
  d <- tibble::as_tibble(tsbl)
  if (!label_col %in% names(d)) rlang::abort(paste0("No `", label_col, "` column in `tsbl`."))
  d$.lab <- as.character(d[[label_col]])
  d$.lab[is.na(d$.lab)] <- ".unlabelled"
  out <- d |>
    dplyr::count(dplyr::across(dplyr::all_of(c(id_col, bout_col))), .data$.lab) |>
    dplyr::mutate(purity = .data$n / sum(.data$n), .by = dplyr::all_of(c(id_col, bout_col))) |>
    dplyr::slice_max(.data$purity, n = 1, with_ties = FALSE, by = dplyr::all_of(c(id_col, bout_col))) |>
    dplyr::transmute(dplyr::across(dplyr::all_of(c(id_col, bout_col))),
                     label = dplyr::na_if(.data$.lab, ".unlabelled"), purity = .data$purity)
  out
}

#' Stage 5: score clusters against labels (and without them)
#'
#' @param cl          Output of cluster_bouts().
#' @param labels      Optional bout-level labels to join (e.g. window_labels()),
#'                    keyed by the columns they share with cl$assignments.
#'                    NULL = use `label_col` in cl$assignments.
#' @param label_col   Label column.
#' @param min_purity  With `labels` from window_labels(): only windows at least
#'                    this pure enter the label-based scores (NULL = all).
#' @param min_n       Behaviours with fewer bouts are left out of the
#'                    label-based scores (as screen_features()).
#' @param order_cols  Columns that, with the individual, define runs of
#'                    consecutive bouts (e.g. "segment"); bouts are consecutive
#'                    when their `bout` numbers differ by 1 within a run. NULL
#'                    = no persistence score (pre-cut bouts, e.g. vultures).
#' @param ceiling     Optional output of rf_ceiling(), stored for plots.
#' @param dataset     A name, carried into the score table.
#' @return A "cluster_eval" object: $scores (one row per K), $rules (each
#'         rule's K and its cost), $confusion (label x cluster counts per K),
#'         $recall (per behaviour per K), $ceiling, $settings.
evaluate_clusters <- function(cl,
                              labels = NULL,
                              label_col = "label",
                              min_purity = NULL,
                              min_n = 10,
                              order_cols = NULL,
                              ceiling = NULL,
                              dataset = NA_character_) {
  if (!inherits(cl, "bout_clusters")) rlang::abort("`cl` must be the output of cluster_bouts().")
  a <- cl$assignments
  id_col <- cl$settings$id_col
  kcols <- paste0("k", cl$settings$k)
  if (!is.null(labels)) {
    by <- intersect(setdiff(names(labels), c(label_col, "purity")), names(a))
    if (!length(by)) rlang::abort("`labels` shares no key columns with the assignments.")
    labels <- tibble::as_tibble(labels)
    for (b in by) if (is.factor(a[[b]]) || is.factor(labels[[b]])) { a[[b]] <- as.character(a[[b]]); labels[[b]] <- as.character(labels[[b]]) }
    a <- dplyr::left_join(dplyr::select(a, -dplyr::any_of(c(label_col, "purity"))), labels, by = by)
  }
  has_lab <- label_col %in% names(a)

  # ---- persistence (label-free) ----------------------------------------------------
  pers <- NULL
  if (!is.null(order_cols)) {
    if (!"bout" %in% names(a)) rlang::abort("Persistence needs a `bout` column in the assignments.")
    grp <- interaction(a[c(id_col, order_cols)], drop = TRUE)
    o <- order(grp, a$bout)
    g <- grp[o]; b <- a$bout[o]
    # pair i = (bout o[i], bout o[i+1]): consecutive if same run and next bout number
    consec <- g[-1] == g[-length(g)] & diff(b) == 1
    pers <- dplyr::bind_rows(lapply(kcols, function(kc) {
      cc <- a[[kc]][o]
      p <- tabulate(cc) / length(cc)
      tibble::tibble(k = as.integer(sub("k", "", kc)),
                     persistence = mean(cc[-1][consec] == cc[-length(cc)][consec]),
                     persistence_chance = sum(p^2), n_pairs = sum(consec))
    }))
  }

  # ---- label-based ---------------------------------------------------------------------
  lab_scores <- NULL; confusion <- NULL; recall <- NULL; n_eval <- NA_integer_
  if (has_lab) {
    keep <- !is.na(a[[label_col]])
    if (!is.null(min_purity) && "purity" %in% names(a)) keep <- keep & a$purity >= min_purity
    L <- as.character(a[[label_col]])
    cnt <- table(L[keep])
    keep <- keep & L %in% names(cnt)[cnt >= min_n]
    L <- L[keep]; n_eval <- sum(keep)
    res <- lapply(kcols, function(kc) {
      cc <- a[[kc]][keep]
      tab <- table(L, cc)
      maj <- stats::setNames(rownames(tab)[apply(tab, 2, which.max)], colnames(tab))
      pred <- unname(maj[as.character(cc)])
      kk <- as.integer(sub("k", "", kc))
      list(
        s = tibble::tibble(k = kk, ari = if (kk == 1) 0 else .ari(cc, L), nmi = .nmi(tab),
                           homogeneity = .hc(tab)[["homogeneity"]], completeness = .hc(tab)[["completeness"]],
                           v_measure = .hc(tab)[["v_measure"]], macro_f1 = .macro_f1(L, pred),
                           n_found = length(unique(maj)), n_behaviours = length(unique(L))),
        conf = tibble::as_tibble(as.data.frame(tab, stringsAsFactors = FALSE)) |>
          dplyr::transmute(k = kk, label = .data$L, cluster = as.integer(.data$cc), n = as.integer(.data$Freq),
                           named_as = unname(maj[as.character(.data$cluster)])),
        rec = tibble::tibble(k = kk, label = sort(unique(L)),
                             n = as.integer(table(L)[sort(unique(L))]),
                             recall = vapply(sort(unique(L)), function(b) mean(pred[L == b] == b), numeric(1)))
      )
    })
    lab_scores <- dplyr::bind_rows(lapply(res, `[[`, "s"))
    confusion <- dplyr::bind_rows(lapply(res, `[[`, "conf"))
    recall <- dplyr::bind_rows(lapply(res, `[[`, "rec"))
  }

  # ---- score table -----------------------------------------------------------------------
  scores <- cl$k_table
  if (!is.null(pers)) scores <- dplyr::left_join(scores, pers, by = "k")
  if (!is.null(lab_scores)) scores <- dplyr::left_join(scores, lab_scores, by = "k")
  scores <- dplyr::bind_cols(tibble::tibble(dataset = dataset, method = cl$settings$method,
                                            n_features = cl$settings$n_features), scores)

  # ---- rules: what each label-free choice cost ----------------------------------------------
  rules <- cl$k_rules[c("rule", "k")]
  if (!is.null(lab_scores)) {
    best <- lab_scores$k[which.max(lab_scores$ari)]
    rules <- dplyr::bind_rows(rules, tibble::tibble(rule = "labels_best_ari", k = best))
    rules <- dplyr::left_join(rules, lab_scores[c("k", "ari", "macro_f1", "n_found", "n_behaviours")], by = "k")
    rules$ari_cost <- max(lab_scores$ari, na.rm = TRUE) - rules$ari
  }
  rules <- dplyr::bind_cols(tibble::tibble(dataset = dataset, method = cl$settings$method), rules)

  structure(list(
    scores = scores, rules = rules, confusion = confusion, recall = recall, ceiling = ceiling,
    settings = list(dataset = dataset, label_col = if (has_lab) label_col else NA_character_,
                    min_purity = min_purity, min_n = min_n, n_evaluated = n_eval, order_cols = order_cols,
                    id_col = id_col, default_k = .default_k(cl))
  ), class = "cluster_eval")
}

# ---- metric helpers ------------------------------------------------------------------
.entropy <- function(p) { p <- p[p > 0]; -sum(p * log(p)) }

.nmi <- function(tab) {
  n <- sum(tab); pij <- tab / n
  hl <- .entropy(rowSums(pij)); hc <- .entropy(colSums(pij))
  if (hl == 0 || hc == 0) return(0)
  mi <- hl + hc - .entropy(as.vector(pij))
  mi / sqrt(hl * hc)
}

# Homogeneity, completeness, V-measure (Rosenberg & Hirschberg 2007);
# tab = labels (rows) x clusters (cols).
.hc <- function(tab) {
  n <- sum(tab); pij <- tab / n
  hl <- .entropy(rowSums(pij)); hc <- .entropy(colSums(pij)); hj <- .entropy(as.vector(pij))
  h_l_given_c <- hj - hc; h_c_given_l <- hj - hl
  hom <- if (hl == 0) 1 else 1 - h_l_given_c / hl
  com <- if (hc == 0) 1 else 1 - h_c_given_l / hc
  c(homogeneity = hom, completeness = com, v_measure = if (hom + com == 0) 0 else 2 * hom * com / (hom + com))
}

# Macro-F1 over the behaviours present in `truth` (absent predictions -> 0).
.macro_f1 <- function(truth, pred) {
  cls <- sort(unique(truth))
  f1 <- vapply(cls, function(b) {
    tp <- sum(pred == b & truth == b); fp <- sum(pred == b & truth != b); fn <- sum(pred != b & truth == b)
    if (tp == 0) return(0)
    2 * tp / (2 * tp + fp + fn)
  }, numeric(1))
  mean(f1)
}

#' Supervised ceiling: random forest, leave individuals out
#'
#' The same features, the same bouts, but trained on labels from other
#' individuals (folds by individual, as for stability). Scores are directly
#' comparable with evaluate_clusters(): macro_f1 against the clusters'
#' named macro_f1, ari against their ari.
#'
#' @param data,features As cluster_bouts().
#' @param labels      Optional bout-level labels to join (as evaluate_clusters()).
#' @param label_col   Label column.
#' @param id_col      Individual column.
#' @param n_folds     Folds by individual.
#' @param min_n       Behaviours with fewer bouts are dropped.
#' @param min_purity  As evaluate_clusters().
#' @param num_trees   Trees per forest.
#' @param seed        Random seed.
#' @return List: $scores (accuracy, macro_f1, ari), $recall (per behaviour).
rf_ceiling <- function(data, features, labels = NULL, label_col = "label", id_col = "id", n_folds = 5,
                       min_n = 10, min_purity = NULL, num_trees = 500, seed = 123) {
  if (inherits(features, "feature_selection")) features <- features$selected
  if (is.data.frame(features)) features <- features$feature
  df <- tibble::as_tibble(data)
  if (!is.null(labels)) {
    by <- intersect(setdiff(names(labels), c(label_col, "purity")), names(df))
    labels <- tibble::as_tibble(labels)
    for (b in by) if (is.factor(df[[b]]) || is.factor(labels[[b]])) { df[[b]] <- as.character(df[[b]]); labels[[b]] <- as.character(labels[[b]]) }
    df <- dplyr::left_join(dplyr::select(df, -dplyr::any_of(c(label_col, "purity"))), labels, by = by)
  }
  keep <- !is.na(df[[label_col]])
  if (!is.null(min_purity) && "purity" %in% names(df)) keep <- keep & df$purity >= min_purity
  cnt <- table(df[[label_col]][keep])
  keep <- keep & df[[label_col]] %in% names(cnt)[cnt >= min_n]
  df <- df[keep, ]
  X <- as.data.frame(df[features]); X[] <- lapply(X, function(v) { v[!is.finite(v)] <- stats::median(v[is.finite(v)]); v })
  y <- factor(df[[label_col]])
  set.seed(seed)
  folds <- .id_folds(as.character(df[[id_col]]), n_folds)
  pred <- character(nrow(X))
  for (f in sort(unique(folds))) {
    tr <- folds != f
    fit <- ranger::ranger(x = X[tr, , drop = FALSE], y = droplevels(y[tr]), num.trees = num_trees,
                          seed = seed, num.threads = 1)
    pred[!tr] <- as.character(stats::predict(fit, X[!tr, , drop = FALSE])$predictions)
  }
  L <- as.character(y)
  list(
    scores = tibble::tibble(model = "random forest (leave individuals out)", n_bouts = length(L),
                            accuracy = mean(pred == L), macro_f1 = .macro_f1(L, pred), ari = .ari(pred, L)),
    recall = tibble::tibble(label = levels(y), n = as.integer(table(y)),
                            recall = vapply(levels(y), function(b) mean(pred[L == b] == b), numeric(1)))
  )
}

#' @export
print.cluster_eval <- function(x, ...) {
  s <- x$settings
  cat("<cluster_eval>", if (!is.na(s$dataset)) s$dataset else "", "\n")
  if (!is.na(s$label_col)) {
    cat("  Label-based scores on", format(s$n_evaluated, big.mark = ","), "bouts",
        if (!is.null(s$min_purity)) paste0("(window purity >= ", s$min_purity, ")") else "", "\n")
    r <- x$rules
    for (i in seq_len(nrow(r))) {
      if (is.na(r$k[i])) next
      cat(sprintf("  %-16s K = %2d  ARI %.2f  macro-F1 %.2f  behaviours found %d/%d\n", r$rule[i], r$k[i],
                  r$ari[i], r$macro_f1[i], r$n_found[i], r$n_behaviours[i]))
    }
    if (!is.null(x$ceiling)) {
      cat(sprintf("  Supervised ceiling (random forest, leave individuals out): macro-F1 %.2f  ARI %.2f\n",
                  x$ceiling$scores$macro_f1, x$ceiling$scores$ari))
    }
  }
  if ("persistence" %in% names(x$scores)) {
    p <- x$scores[x$scores$k == s$default_k, ]
    cat(sprintf("  Persistence at K = %d: %.2f of consecutive windows stay in their cluster (chance %.2f)\n",
                p$k, p$persistence, p$persistence_chance))
  }
  cat("  Tables: $scores, $rules, $confusion, $recall | plot(x, 'k' | 'confusion' | 'recall')\n")
  invisible(x)
}

#' Plot a cluster_eval object
#'
#' @param x    Output of evaluate_clusters().
#' @param type "k": label-based scores against K, with the K each label-free
#'             rule picked and the supervised ceiling; "confusion": behaviours x
#'             clusters at one K (share of each behaviour per cluster);
#'             "recall": per-behaviour recall after naming, at one K.
#' @param k    For "confusion" / "recall". Default: the clustering's default K.
#' @param ...  Unused.
plot.cluster_eval <- function(x, type = c("k", "confusion", "recall"), k = NULL, ...) {
  type <- match.arg(type)
  if (is.na(x$settings$label_col)) rlang::abort("No labels were evaluated.")
  k <- k %||% x$settings$default_k
  ttl <- if (!is.na(x$settings$dataset)) paste0(x$settings$dataset, ": ") else ""
  if (type == "k") {
    long <- tidyr::pivot_longer(x$scores[c("k", "ari", "macro_f1", "v_measure")], -"k",
                                names_to = "score", values_to = "value")
    long$score <- factor(long$score, c("ari", "macro_f1", "v_measure"),
                         c("ARI", "Macro-F1 after naming (optimistic)", "V-measure"))
    rr <- x$rules[!is.na(x$rules$k) & x$rules$rule != "labels_best_ari", c("rule", "k")]
    rr <- dplyr::left_join(rr, long, by = "k", relationship = "many-to-many")
    rr <- rr |> dplyr::mutate(nudge = (dplyr::row_number() - 1) * 0.035, .by = c("k", "score"))
    p <- ggplot2::ggplot(long, ggplot2::aes(.data$k, .data$value)) +
      ggplot2::geom_line(colour = "grey40") + ggplot2::geom_point(colour = "grey40", size = 1.5) +
      ggplot2::geom_point(data = rr, ggplot2::aes(y = .data$value + .data$nudge, colour = .data$rule), size = 3) +
      ggplot2::facet_wrap(~ score, ncol = 1) +
      ggplot2::scale_colour_manual(values = c(largest_stable = "#0072B2", gap = "#D55E00", ch = "#009E73",
                                              db = "#E69F00", silhouette = "#CC79A7"), name = "K picked by") +
      ggplot2::scale_x_continuous(breaks = sort(unique(long$k))) +
      ggplot2::labs(x = "Number of clusters (K)", y = NULL, title = paste0(ttl, "how good is each label-free choice of K?"),
                    subtitle = "Lines: scores against the labels at every K. Points: the K each rule chose (stacked if several).") +
      ggplot2::theme_bw() + ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
    if (!is.null(x$ceiling)) {
      ce <- tibble::tibble(score = factor(c("ARI", "Macro-F1 after naming (optimistic)"), levels(long$score)),
                           value = c(x$ceiling$scores$ari, x$ceiling$scores$macro_f1))
      p <- p + ggplot2::geom_hline(data = ce, ggplot2::aes(yintercept = .data$value), linetype = 2, colour = "grey20") +
        ggplot2::labs(caption = "Dashed: supervised random forest on the same features, leave individuals out.")
    }
    return(p)
  }
  if (type == "confusion") {
    d <- x$confusion[x$confusion$k == k, ]
    if (!nrow(d)) rlang::abort(paste0("K = ", k, " not evaluated."))
    d <- d |> dplyr::mutate(share = .data$n / sum(.data$n), .by = "label")
    sizes <- d |> dplyr::summarise(n = sum(.data$n), .by = c("cluster", "named_as"))
    d$cl_lab <- factor(paste0(d$cluster, "\n(", d$named_as, ")"),
                       levels = paste0(sizes$cluster, "\n(", sizes$named_as, ")")[order(sizes$cluster)])
    return(ggplot2::ggplot(d, ggplot2::aes(.data$cl_lab, .data$label, fill = .data$share)) +
      ggplot2::geom_tile(colour = "white") +
      ggplot2::geom_text(ggplot2::aes(label = ifelse(.data$n > 0, .data$n, "")), size = 3) +
      ggplot2::scale_fill_gradient(low = "white", high = "#0072B2", limits = c(0, 1), name = "Share of\nbehaviour") +
      ggplot2::labs(x = "Cluster (named after its majority behaviour)", y = "Behaviour (label)",
                    title = paste0(ttl, "behaviours x clusters at K = ", k),
                    subtitle = "Numbers: bouts. Colour: share of each behaviour's bouts in that cluster (rows sum to 1).") +
      ggplot2::theme_bw() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(size = if (k > 8) 7 else 9)))
  }
  d <- x$recall[x$recall$k == k, ]
  ggplot2::ggplot(d, ggplot2::aes(stats::reorder(.data$label, .data$recall), .data$recall)) +
    ggplot2::geom_col(fill = "grey40") +
    ggplot2::geom_text(ggplot2::aes(label = paste0("n=", .data$n)), hjust = -0.1, size = 3) +
    ggplot2::coord_flip(ylim = c(0, 1.12)) +
    ggplot2::labs(x = NULL, y = "Recall after naming clusters by majority (optimistic)",
                  title = paste0(ttl, "which behaviours are found at K = ", k, "?")) +
    ggplot2::theme_bw()
}


#' Check the choice of how many features against the labels
#'
#' For every number of features select_features() tried (most relevant first)
#' and every K, k-means on all bouts scored against the labels:
#'   ari          agreement with the labels
#'   macro_f1     after naming each cluster by its majority behaviour
#'                (optimistic, as in evaluate_clusters())
#'   n_found      behaviours that are the majority of at least one cluster,
#'                out of n_behaviours
#' Shows whether the label-free choice of n (stability) lands where the labels
#' would have put it, and whether more features find more behaviours. Uses
#' labels, so it belongs to stage 5, never to choosing.
#'
#' @param sel        Output of select_features() (with n = "stable").
#' @param data       The feature table sel was made from.
#' @param labels     Optional bout-level labels to join (as evaluate_clusters()).
#' @param label_col  Label column.
#' @param min_n      Behaviours with fewer bouts are left out of the scores.
#' @param k          K values to score (default: those select_features() used
#'                   for stability). Larger K shows over-cluster-then-name;
#'                   stability is NA where it was not computed.
#' @param dataset    Name for the table.
#' @param max_bouts  Larger datasets are scored on a random sample of this many
#'                   bouts (as select_features()).
#' @param seed       Random seed.
#' @return Tibble: dataset, n, k, stability (from sel), ari, macro_f1,
#'         n_found, n_behaviours; attribute "n_chosen". plot_selection_check()
#'         draws it.
evaluate_selection <- function(sel, data, labels = NULL, label_col = "label", min_n = 10,
                               k = NULL, dataset = NA_character_, max_bouts = 20000, seed = 123) {
  if (!inherits(sel, "feature_selection") || is.null(sel$n_curve)) {
    rlang::abort("`sel` must come from select_features(n = \"stable\").")
  }
  df <- tibble::as_tibble(data)
  if (!is.null(labels)) {
    by <- intersect(setdiff(names(labels), c(label_col, "purity")), names(df))
    labels <- tibble::as_tibble(labels)
    for (b in by) if (is.factor(df[[b]]) || is.factor(labels[[b]])) { df[[b]] <- as.character(df[[b]]); labels[[b]] <- as.character(labels[[b]]) }
    df <- dplyr::left_join(dplyr::select(df, -dplyr::any_of(c(label_col, "purity"))), labels, by = by)
  }
  set.seed(seed)
  if (nrow(df) > max_bouts) df <- df[sort(sample(nrow(df), max_bouts)), ] # random sample, as select_features()
  L <- as.character(df[[label_col]])
  cnt <- table(L)
  ok <- !is.na(L) & L %in% names(cnt)[cnt >= min_n]
  kept <- sel$ranking$feature[sel$ranking$status %in% c("selected", "beyond_n")]
  kept <- kept[order(sel$ranking$relevance_rank[match(kept, sel$ranking$feature)])]
  X <- as.matrix(df[kept]); storage.mode(X) <- "double"; X[!is.finite(X)] <- NA
  Z_all <- .norm_features(X, sel$settings$norm_method, scale_cols = TRUE)
  set.seed(seed)
  k <- sort(unique(k %||% sel$settings$k))
  k <- k[k >= 2]
  Lok <- L[ok]
  out <- dplyr::bind_rows(lapply(unique(sel$n_curve$n), function(nn) {
    Z <- Z_all[, seq_len(nn), drop = FALSE]
    dplyr::bind_rows(lapply(k, function(kk) {
      cl <- suppressWarnings(stats::kmeans(Z, kk, nstart = 10, iter.max = 100))$cluster[ok]
      tab <- table(Lok, cl)
      maj <- stats::setNames(rownames(tab)[apply(tab, 2, which.max)], colnames(tab))
      pred <- unname(maj[as.character(cl)])
      tibble::tibble(n = nn, k = kk, ari = .ari(cl, Lok), macro_f1 = .macro_f1(Lok, pred),
                     n_found = length(unique(maj)), n_behaviours = length(unique(Lok)))
    }))
  }))
  out <- dplyr::left_join(out, sel$n_curve[c("n", "k", "stability")], by = c("n", "k")) |>
    dplyr::relocate("stability", .after = "k")
  out <- dplyr::bind_cols(tibble::tibble(dataset = dataset), out)
  attr(out, "n_chosen") <- sel$settings$n_chosen
  out
}

#' Plot evaluate_selection(): stability and label agreement against n
#'
#' @param chk   Output of evaluate_selection().
#' @param title Optional title.
plot_selection_check <- function(chk, title = NULL) {
  sc <- intersect(c("stability", "ari", "macro_f1"), names(chk))
  long <- tidyr::pivot_longer(chk, dplyr::all_of(sc), names_to = "score", values_to = "value")
  long <- long[!is.na(long$value), ]
  long$score <- factor(long$score, c("stability", "ari", "macro_f1"),
                       c("Stability across individuals (label-free; chooses n)", "Agreement with labels (ARI; check only)",
                         "Macro-F1 after naming clusters (labels; check only)"))
  mean_n <- long |> dplyr::summarise(value = mean(.data$value, na.rm = TRUE), .by = c("n", "score"))
  ggplot2::ggplot(long, ggplot2::aes(.data$n, .data$value)) +
    ggplot2::geom_line(ggplot2::aes(group = .data$k, colour = factor(.data$k)), alpha = 0.6) +
    ggplot2::geom_line(data = mean_n, colour = "black", linewidth = 1) +
    ggplot2::geom_vline(xintercept = attr(chk, "n_chosen"), colour = "#D55E00", linetype = 2) +
    ggplot2::facet_wrap(~ score, ncol = 1, scales = "free_y") +
    ggplot2::scale_x_continuous(trans = "log2", breaks = unique(chk$n)) +
    ggplot2::scale_colour_viridis_d(name = "K", end = 0.9) +
    ggplot2::labs(x = "Number of features (most relevant first, log scale)", y = NULL,
                  title = title %||% "Does the label-free choice of n land where the labels would?",
                  subtitle = "Black: mean over K. Dashed orange: n chosen by stability.") +
    ggplot2::theme_bw() + ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
}
