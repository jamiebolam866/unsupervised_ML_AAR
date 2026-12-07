# summarise_pipeline.R ----------------------------------------------------------
# summarise_pipeline(res): the seven questions of "Reading the outputs, in
# order" (README.md), answered in plain sentences from one dataset's pipeline
# run (07_cluster.R saves it as pipeline_<dataset>.rds and summary.txt).
#
# It only reads what the pipeline already computed; nothing new is fitted.

# Short readable name for a feature column: "acc_y min", "q_sd (xyz)".
.short_feature <- function(f) {
  p <- strsplit(f, "__", fixed = TRUE)
  vapply(p, function(x) {
    if (length(x) != 3) return(f[1])
    stream <- if (grepl("_", sub("^acc_", "", x[2]))) "xyz" else x[2]
    if (stream == "xyz") paste0(x[3], " (xyz)") else paste(x[2], x[3])
  }, character(1))
}

.fmt <- function(x, d = 2) formatC(x, format = "f", digits = d)
.pct <- function(x) paste0(round(100 * x), "%")

#' Plain-language summary of one pipeline run
#'
#' @param res     One dataset's results: list(selected, sel_check, cl, ev,
#'                ceiling, profiles), as saved by 07_cluster.R
#'                (read_tidy("pipeline_vultures")).
#' @param dataset Name to print (default: from the evaluation).
#' @param k       K to describe in questions 5-6 (default: the run's default K,
#'                the largest any rule picked).
#' @param data    The feature table, only needed to describe a K other than
#'                the one whose profiles were saved.
#' @param tsbl_name Name of the windows tsibble, for the hint in question 7.
#' @param rds_name Name the run was saved under in 01_tidy_data/, for the same
#'                hint (default "pipeline_<dataset>").
#' @param id_dominance Share of a cluster's bouts from one individual above
#'                which the cluster is called "dominated" (question 6).
#' @return The summary lines (invisibly); also printed.
summarise_pipeline <- function(res, dataset = NULL, k = NULL, data = NULL, tsbl_name = "<windows tsibble>",
                               rds_name = NULL, id_dominance = 0.5) {
  sel <- res$selected; cl <- res$cl; ev <- res$ev; chk <- res$sel_check
  dataset <- dataset %||% ev$settings$dataset %||% "dataset"
  k <- k %||% ev$settings$default_k
  rds_name <- rds_name %||% paste0("pipeline_", dataset)
  out <- c(paste0("==== ", dataset, ": what the pipeline found ===="), "")
  add <- function(...) out <<- c(out, paste0(...))

  # 1 features ------------------------------------------------------------------------
  r <- sel$ranking; s <- sel$selected
  n_copy <- sum(r$status %in% "near_copy")
  add("1. WHICH FEATURES? ", nrow(s), " of ", sel$settings$n_candidates, " kept: ",
      paste(.short_feature(s$feature), collapse = ", "), ".")
  copies <- r[r$status %in% "near_copy" & r$copy_of %in% s$feature, ]
  if (nrow(copies)) {
    ex <- utils::head(copies, 3)
    add("   ", n_copy, " were near-copies of a more relevant feature, e.g. ",
        paste0(.short_feature(ex$feature), " (copy of ", .short_feature(ex$copy_of), ")", collapse = "; "), ".")
  }
  if (any(s$id_flag)) {
    add("   Flagged as varying mostly between individuals (id_share >= ", sel$settings$id_flag, "): ",
        paste0(.short_feature(s$feature[s$id_flag]), " (", .fmt(s$id_share[s$id_flag]), ")", collapse = ", "),
        ". Could be time budgets or tag fit.")
  }
  ob <- table(factor(s$onboard, levels = .onboard_levels))
  ob <- ob[ob > 0]
  add("   On a tag they need: ", paste0(names(ob), " (", ob, ")", collapse = ", "), ".")
  add("")

  # 2 how many features ---------------------------------------------------------------
  add("2. HOW MANY FEATURES? ", sel$settings$rule, " -> ", sel$settings$n_chosen,
      " (ranked by ", if (identical(sel$settings$relevance, "mcfs")) "MCFS" else "Laplacian score", ").")
  if (!is.null(sel$n_summary)) {
    ns <- sel$n_summary
    add("   Mean stability by number of features: ", paste0(ns$n, " = ", .fmt(ns$stability), collapse = ", "), ".")
  }
  if (!is.null(chk) && "ari" %in% names(chk)) {
    m <- chk |> dplyr::summarise(ari = mean(.data$ari, na.rm = TRUE),
                                 f1 = if ("macro_f1" %in% names(chk)) max(.data$macro_f1, na.rm = TRUE) else NA,
                                 found = if ("n_found" %in% names(chk)) max(.data$n_found) else NA, .by = "n")
    best <- m$n[which.max(m$ari)]
    add("   Check with labels: mean ARI over K was highest with ", best, " features (",
        .fmt(max(m$ari)), "; ", .fmt(m$ari[m$n == sel$settings$n_chosen]), " with the chosen ",
        sel$settings$n_chosen, ").")
    if (!all(is.na(m$found))) {
      add("   Most behaviours found (any K tested): ", paste0(m$n, " features = ", m$found, collapse = ", "),
          " of ", max(chk$n_behaviours), ".")
    }
  }
  add("")

  # 3 how many clusters -----------------------------------------------------------------
  kr <- cl$k_rules[!is.na(cl$k_rules$k), ]
  add("3. HOW MANY CLUSTERS? ", paste0(kr$rule, " = ", kr$k, collapse = ", "), ".")
  add(if (length(unique(kr$k)) == 1) "   The rules agree." else
    paste0("   The rules disagree (", min(kr$k), " to ", max(kr$k),
           "): low K is the strongest single split, high K is finer structure to name."))
  if (any(kr$rule == "gap" & kr$k == 1)) add("   The gap statistic finds no structure beyond one group.")
  add("")

  # 4 how good ----------------------------------------------------------------------------
  if (!is.na(ev$settings$label_col)) {
    rr <- ev$rules[!is.na(ev$rules$k), ]
    best <- rr[rr$rule == "labels_best_ari", ]
    add("4. HOW GOOD WAS EACH CHOICE OF K? Best K by the labels: ", best$k, " (ARI ", .fmt(best$ari),
        ", ", best$n_found, " of ", best$n_behaviours, " behaviours found).")
    for (i in which(rr$rule != "labels_best_ari")) {
      add(sprintf("   %-15s K = %2d: ARI %s (cost %s), macro-F1 %s, %d of %d behaviours found",
                  rr$rule[i], rr$k[i], .fmt(rr$ari[i]), .fmt(rr$ari_cost[i]), .fmt(rr$macro_f1[i]),
                  rr$n_found[i], rr$n_behaviours[i]))
    }
    if (!is.null(res$ceiling)) {
      add("   Supervised ceiling (random forest, other individuals): ARI ", .fmt(res$ceiling$scores$ari),
          ", macro-F1 ", .fmt(res$ceiling$scores$macro_f1), ".")
    }
    add("")

    # 5 which behaviours merge ----------------------------------------------------------
    cf <- ev$confusion[ev$confusion$k == k, ]
    rc <- ev$recall[ev$recall$k == k, ]
    add("5. WHICH BEHAVIOURS END UP TOGETHER? (K = ", k, "; clusters named by their majority behaviour)")
    for (b in rc$label[order(-rc$recall)]) {
      cb <- cf[cf$label == b & cf$n > 0, ]
      cb <- cb[order(-cb$n), ]
      cb$share <- cb$n / sum(cb$n)
      top <- utils::head(cb, 2)
      where <- paste0("cluster ", top$cluster, " (", top$named_as, ", ", .pct(top$share), ")", collapse = ", ")
      rec <- rc$recall[rc$label == b]
      tag <- if (rec == 0) "NOT FOUND" else if (rec < 0.5) "mostly missed" else "found"
      add(sprintf("   %-12s %-14s recall %s; mostly in %s", b, tag, .fmt(rec), where))
    }
    add("")
  } else {
    add("4-5. No labels: nothing to check against. Go to 6 and 7.")
    add("")
  }

  # 6 clusters --------------------------------------------------------------------------
  prof <- if (!is.null(res$profiles) && identical(as.integer(attr(res$profiles, "k")), as.integer(k))) {
    res$profiles
  } else if (!is.null(data)) {
    cluster_profiles(cl, data, k = k)
  } else {
    rlang::abort(paste0("Cluster profiles were saved for K = ", attr(res$profiles, "k"),
                        "; pass `data` (the feature table) to describe K = ", k, "."))
  }
  add("6. WHAT DOES EACH CLUSTER LOOK LIKE? (K = ", k, "; medians)")
  desc <- intersect(c("ODBA", "pitch", "roll", "freq_z"), names(prof))
  named <- if (!is.na(ev$settings$label_col)) {
    dplyr::distinct(ev$confusion[ev$confusion$k == k, c("cluster", "named_as")])
  } else NULL
  for (i in seq_len(nrow(prof))) {
    p <- prof[i, ]
    nm <- if (!is.null(named)) paste0(" [", named$named_as[named$cluster == p$cluster], "]") else ""
    vals <- paste0(desc, " ", signif(unlist(p[desc]), 2), collapse = ", ")
    dom <- if (p$top_id_share >= id_dominance) paste0("; ", .pct(p$top_id_share), " from ", p$top_id, " (dominated)") else ""
    add(sprintf("   %2d%s: %s of bouts, %d individuals; %s%s", p$cluster, nm, .pct(p$share), p$n_ids, vals, dom))
  }
  if ("persistence" %in% names(ev$scores)) {
    ps <- ev$scores[ev$scores$k == k, ]
    add("   Persistence: ", .pct(ps$persistence), " of consecutive windows stay in their cluster (chance ",
        .pct(ps$persistence_chance), ").")
  }
  add("")

  # 7 next --------------------------------------------------------------------------------
  add("7. NEXT: look at the clusters in the raw signal, then name them:")
  add("   res <- read_tidy(\"", rds_name, "\")")
  add("   x <- add_clusters(read_tidy(\"", tsbl_name, "\"), res$cl, k = ", k, ")")
  add("   plot_signal(x, c(acc_x, acc_y, acc_z), mode = \"time\", id = \"<an id>\", shade_by = \"cluster_k", k, "\", fs = <Hz>)")
  add("   named <- name_clusters(res$cl, k = ", k, ", names = c(`1` = \"...\", ...)); time_budget(named)")

  cat(out, sep = "\n")
  invisible(out)
}
