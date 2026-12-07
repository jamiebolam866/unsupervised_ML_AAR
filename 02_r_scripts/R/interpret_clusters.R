# interpret_clusters.R ----------------------------------------------------------
# Pipeline stage 6: name clusters by looking at the signal, as a user without
# labels would, then merge and name them.
#
#   cluster_profiles(cl, data)     one row per cluster: size, how many
#                                  individuals use it and how much the top one
#                                  dominates, and the median of a few readable
#                                  features (intensity, posture, rhythm)
#   plot_profiles(prof)            the same as a heatmap
#   name_clusters(cl, k, names)    cluster -> behaviour name (several clusters
#                                  may share a name: merging)
#   time_budget(named)             share of each named behaviour per individual
#
# Look at the clusters themselves too: add_clusters(tsbl, cl) then
# plot_signal(..., shade_by = "cluster_k<K>").

# Readable features used by default, if present (first match per pattern).
.profile_patterns <- c(
  ODBA = "^dba__.*__ODBA$",
  VeDBA = "^dba__.*__VeDBA$",
  pitch = "^orient__.*__pitch_mean$",
  roll = "^orient__.*__roll_mean$",
  sd_x = "^stat__acc_x__sd$",
  sd_y = "^stat__acc_y__sd$",
  sd_z = "^stat__acc_z__sd$",
  freq_x = "^freq__acc_x__freqmain$",
  freq_y = "^freq__acc_y__freqmain$",
  freq_z = "^freq__acc_z__freqmain$"
)

#' Describe each cluster at one K
#'
#' @param cl       Output of cluster_bouts().
#' @param data     The feature table cl was fitted on (calc_features()
#'                 output); may hold more features than were clustered.
#' @param k        K to describe. Default: the clustering's default K.
#' @param describe Named character vector of feature columns to summarise
#'                 (names = short labels). Default: ODBA, VeDBA, pitch, roll,
#'                 sd and dominant frequency per axis, where present.
#' @return Tibble, one row per cluster: cluster, n, share, n_ids, top_id,
#'         top_id_share (share of the cluster's bouts from its most common
#'         individual), then the median of each described feature.
cluster_profiles <- function(cl, data, k = NULL, describe = NULL) {
  if (!inherits(cl, "bout_clusters")) rlang::abort("`cl` must be the output of cluster_bouts().")
  k <- k %||% .default_k(cl)
  kc <- paste0("k", k)
  if (!kc %in% names(cl$assignments)) rlang::abort(paste0("K = ", k, " was not fitted."))
  if (nrow(data) != nrow(cl$assignments)) rlang::abort("`data` must be the feature table `cl` was fitted on (same rows).")
  if (is.null(describe)) {
    hit <- vapply(.profile_patterns, function(p) { m <- grep(p, names(data), value = TRUE); if (length(m)) m[1] else NA_character_ }, character(1))
    describe <- hit[!is.na(hit)]
  }
  id_col <- cl$settings$id_col
  d <- tibble::tibble(cluster = cl$assignments[[kc]], id = as.character(cl$assignments[[id_col]]))
  for (nm in names(describe)) d[[nm]] <- data[[describe[[nm]]]]
  top <- d |> dplyr::count(.data$cluster, .data$id) |>
    dplyr::mutate(share = .data$n / sum(.data$n), .by = "cluster") |>
    dplyr::slice_max(.data$share, n = 1, with_ties = FALSE, by = "cluster") |>
    dplyr::select("cluster", top_id = "id", top_id_share = "share")
  prof <- d |>
    dplyr::summarise(n = dplyr::n(), n_ids = dplyr::n_distinct(.data$id),
                     dplyr::across(dplyr::all_of(names(describe)), ~ stats::median(.x, na.rm = TRUE)),
                     .by = "cluster") |>
    dplyr::mutate(share = .data$n / sum(.data$n), .after = "n") |>
    dplyr::left_join(top, by = "cluster") |>
    dplyr::relocate("top_id", "top_id_share", .after = "n_ids") |>
    dplyr::arrange(.data$cluster)
  attr(prof, "k") <- k
  attr(prof, "describe") <- describe
  attr(prof, "n_individuals") <- length(unique(d$id))
  prof
}

#' Heatmap of cluster profiles
#'
#' Colour = the cluster's median relative to the other clusters (z-score
#' across clusters, per feature); text = the median itself. Row labels give
#' size and how far one individual dominates the cluster.
#'
#' @param prof  Output of cluster_profiles().
#' @param title Optional title.
plot_profiles <- function(prof, title = NULL) {
  desc <- names(attr(prof, "describe"))
  long <- tidyr::pivot_longer(prof[c("cluster", desc)], -"cluster", names_to = "feature", values_to = "median") |>
    dplyr::mutate(z = (.data$median - mean(.data$median, na.rm = TRUE)) / stats::sd(.data$median, na.rm = TRUE),
                  .by = "feature")
  long$z[!is.finite(long$z)] <- 0
  lab <- paste0(prof$cluster, "  (n = ", format(prof$n, big.mark = ","), ", ", prof$n_ids, " ids, top id ",
                round(100 * prof$top_id_share), "%)")
  long$row <- factor(lab[match(long$cluster, prof$cluster)], levels = rev(lab))
  long$feature <- factor(long$feature, levels = desc)
  ggplot2::ggplot(long, ggplot2::aes(.data$feature, .data$row, fill = .data$z)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = signif(.data$median, 2)), size = 3) +
    ggplot2::scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00", name = "Relative\n(z across\nclusters)") +
    ggplot2::labs(x = NULL, y = "Cluster",
                  title = title %||% paste0("What does each cluster look like? (K = ", attr(prof, "k"), ")"),
                  subtitle = paste0("Text: median per cluster. Colour: high or low relative to the other clusters.\n",
                                    "A cluster mostly from one individual (high top id share) may be that animal, not a behaviour.")) +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

#' Name (and merge) clusters
#'
#' @param cl    Output of cluster_bouts().
#' @param k     K whose clusters are named.
#' @param names Named character vector: cluster number -> behaviour name,
#'              e.g. c(`1` = "rest", `2` = "rest", `3` = "walk"). Clusters
#'              given the same name are merged; clusters left out get NA.
#' @return cl$assignments with columns `cluster` (at K) and `behaviour`.
name_clusters <- function(cl, k, names) {
  kc <- paste0("k", k)
  if (!kc %in% names(cl$assignments)) rlang::abort(paste0("K = ", k, " was not fitted."))
  miss <- setdiff(as.character(seq_len(k)), base::names(names))
  if (length(miss)) rlang::warn(paste0("Cluster(s) without a name (NA): ", paste(miss, collapse = ", ")))
  out <- cl$assignments
  out$cluster <- out[[kc]]
  out$behaviour <- unname(names[as.character(out$cluster)])
  out
}

#' Time budget: share of each named behaviour per individual
#'
#' @param named   Output of name_clusters().
#' @param id_col  Individual column.
time_budget <- function(named, id_col = "id") {
  named |>
    dplyr::count(dplyr::across(dplyr::all_of(id_col)), .data$behaviour) |>
    dplyr::mutate(share = .data$n / sum(.data$n), .by = dplyr::all_of(id_col)) |>
    dplyr::arrange(.data[[id_col]], dplyr::desc(.data$share))
}
