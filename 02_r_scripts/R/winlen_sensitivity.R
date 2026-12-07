# winlen_sensitivity.R --------------------------------------------------------
# How sensitive is ODBA (or PDBA) to the smoothing window?
#
# Runs calc_features(feature_set = "rabc_time1") over a grid of windows
# given in SECONDS, then asks three questions of the resulting ODBA values:
#
#   1. Magnitude   How does ODBA change with the window, per behaviour?
#                  (median and IQR by label; median relative to a reference)
#   2. Separation  Does ODBA still tell behaviours apart?
#                  * Kruskal-Wallis epsilon^2 across all labels (0-1)
#                  * pairwise separability = max(AUC, 1 - AUC) for every pair
#                    of labels (0.5 = no separation, 1 = perfect); the median
#                    and minimum over pairs are summarised
#   3. Stability   Does the ORDER of bouts by ODBA change? Spearman rank
#                  correlation of every window with the reference window.
#                  Also reported: the share of each bout lost to edge NAs.
#
# Requires: calc_features.R sourced first (for calc_features()), plus dplyr,
#           tidyr, purrr,
#           tidyselect, tsibble, rlang; ggplot2 for the plots (optional).

#' Sensitivity of ODBA/PDBA to the smoothing window
#'
#' @param data      A tsibble in the tidy sensor format (see calc_features).
#' @param cols      Accelerometer axes, tidyselect. With fewer than three axes
#'                  PDBA is analysed instead of ODBA, as in calc_features().
#' @param fs        Sampling rate in Hz (required).
#' @param winlen_s  Windows to test, in seconds. Windows that resolve to the
#'                  same odd number of samples are collapsed, and windows as
#'                  long as a typical bout are dropped (both with a message).
#' @param ref_s     Reference window (seconds) for the relative-magnitude and
#'                  rank-correlation comparisons. Added to the grid if missing.
#' @param label_col Name of the behaviour label column. If absent, only
#'                  magnitude and stability are analysed.
#' @param sensors   Optional sensor table passed to calc_features() (see
#'                  calculate_features.R); NULL treats acc_x/y/z as one
#'                  accelerometer.
#' @param min_n     Labels with fewer bouts than this are left out of the
#'                  separation statistics (noisy with few bouts).
#' @param plot      Build ggplot2 figures (needs ggplot2).
#' @param verbose   Print progress messages and the overview table.
#'
#' @return A list: `overview` (one row per window), `by_label`, `pairs`
#'   (pairwise separability), `rank_cor` (window x window Spearman matrix),
#'   `data` (bout-level values for every window), `plots`, `metric`.
#' @examples
#' res <- winlen_sensitivity(vultures_tsbl, fs = 20)
#' res$overview
#' res$plots$separation
winlen_sensitivity <- function(
    data,
    cols = c(acc_x, acc_y, acc_z),
    fs,
    winlen_s = c(0.25, 0.5, 1, 1.5, 2, 3),
    ref_s = 1,
    label_col = "label",
    min_n = 10,
    sensors = NULL,
    plot = TRUE,
    verbose = TRUE
) {
    say <- function(...) if (verbose) rlang::inform(paste0(...))

    # ---- checks ----------------------------------------------------------------
    if (!exists("calc_features", mode = "function")) {
        rlang::abort(
            "Source calculate_features.R first (this builds on calc_features())."
        )
    }
    if (!tsibble::is_tsibble(data)) {
        rlang::abort("`data` must be a tsibble in the tidy sensor format.")
    }
    if (
        missing(fs) ||
            !is.numeric(fs) ||
            length(fs) != 1 ||
            is.na(fs) ||
            fs <= 0
    ) {
        rlang::abort(
            "`fs`, the sampling rate in Hz, is required (e.g. `fs = 20`)."
        )
    }
    if (!is.numeric(winlen_s) || any(is.na(winlen_s)) || any(winlen_s <= 0)) {
        rlang::abort("`winlen_s` must be positive numbers of seconds.")
    }

    keys <- tsibble::key_vars(data)
    df <- tibble::as_tibble(data)
    sig <- names(tidyselect::eval_select(rlang::enquo(cols), df))
    has_label <- label_col %in% names(df)
    if (!has_label) {
        say(
            "No `",
            label_col,
            "` column: separation statistics will be skipped."
        )
    }

    n_per_bout <- dplyr::count(df, dplyr::across(dplyr::all_of(keys)))$n
    med_len <- stats::median(n_per_bout)

    # ---- window grid -----------------------------------------------------------
    ws <- sort(unique(c(winlen_s, ref_s)))
    n_s <- vapply(
        ws,
        function(s) {
            tryCatch(.resolve_winlen(NULL, s, fs, TRUE), error = function(e) {
                NA_integer_
            })
        },
        integer(1)
    )

    too_short <- is.na(n_s) # under 3 samples at this fs
    pref <- order(ws != ref_s) # reference first, so it survives de-duplication
    first_hit <- logical(length(ws))
    first_hit[pref] <- !duplicated(n_s[pref])
    dup <- !first_hit & !too_short
    too_long <- !is.na(n_s) & n_s >= med_len # window as long as the bout: all NA

    if (any(ws[too_short] == ref_s) || any(ws[too_long] == ref_s)) {
        rlang::abort(
            "The reference window is unusable at this `fs` / bout length; choose another `ref_s`."
        )
    }
    if (any(too_short)) {
        say(
            "Dropped (under 3 samples at ",
            fs,
            " Hz): ",
            paste(ws[too_short], collapse = ", "),
            " s"
        )
    }
    if (any(dup)) {
        say(
            "Dropped (same odd sample count as another window): ",
            paste(ws[dup], collapse = ", "),
            " s"
        )
    }
    if (any(too_long)) {
        say(
            "Dropped (as long as a median bout, ",
            med_len,
            " samples): ",
            paste(ws[too_long], collapse = ", "),
            " s"
        )
    }
    use <- !too_short & !dup & !too_long
    ws <- ws[use]
    n_s <- n_s[use]
    if (length(ws) < 2) {
        rlang::abort("Fewer than two usable windows; widen `winlen_s`.")
    }
    say(
        "Windows tested: ",
        paste0(ws, " s (", n_s, " samples)", collapse = ", ")
    )

    # ---- ODBA / PDBA at every window -------------------------------------------
    long <- purrr::map2(ws, n_s, function(s, k) {
        f <- calc_features(
            data,
            dplyr::all_of(sig),
            feature_set = "rabc_time1",
            sensors = sensors,
            winlen_dba_s = s,
            fs = fs,
            verbose = FALSE
        )
        dyn <- grep("^dba__.*__(ODBA|PDBA_.+)$", names(f), value = TRUE)
        out <- f[keys]
        if (has_label) {
            out$label <- as.character(f[[label_col]])
        }
        out$winlen_s <- s
        out$winlen_samples <- k
        out$metric <- sub(".*__", "", dyn)
        out$dba <- f[[dyn]]
        out
    }) |>
        purrr::list_rbind()
    metric <- unique(long$metric)

    # ---- 1. magnitude ------------------------------------------------------------
    by_label <- NULL
    if (has_label) {
        by_label <- long |>
            dplyr::filter(!is.na(dba), !is.na(label)) |>
            dplyr::summarise(
                n = dplyr::n(),
                median = stats::median(dba),
                q25 = stats::quantile(dba, 0.25),
                q75 = stats::quantile(dba, 0.75),
                .by = c(label, winlen_s, winlen_samples)
            ) |>
            dplyr::mutate(
                median_rel_ref = median / median[winlen_s == ref_s],
                .by = label
            ) |>
            dplyr::arrange(label, winlen_s)
    }

    # ---- 3. stability (rank correlation between windows) ---------------------------
    wide <- tidyr::pivot_wider(
        long[c(keys, "winlen_s", "dba")],
        id_cols = dplyr::all_of(keys),
        names_from = winlen_s,
        values_from = dba
    )
    rank_cor <- stats::cor(
        as.matrix(wide[as.character(ws)]),
        method = "spearman",
        use = "pairwise.complete.obs"
    )

    # ---- 2. separation -------------------------------------------------------------
    pairs <- NULL
    sep <- tibble::tibble(
        winlen_s = ws,
        epsilon2 = NA_real_,
        median_pair_sep = NA_real_,
        min_pair_sep = NA_real_
    )
    if (has_label) {
        res <- lapply(ws, function(s) {
            .separation(long[long$winlen_s == s, ], min_n)
        })
        sep$epsilon2 <- vapply(res, function(r) r$eps2, numeric(1))
        pairs <- purrr::map2(res, ws, function(r, s) {
            if (nrow(r$pairs)) dplyr::mutate(r$pairs, winlen_s = s)
        }) |>
            purrr::list_rbind()
        if (nrow(pairs)) {
            ps <- pairs |>
                dplyr::summarise(
                    median_pair_sep = stats::median(sep),
                    min_pair_sep = min(sep),
                    .by = winlen_s
                )
            sep$median_pair_sep <- ps$median_pair_sep[match(ws, ps$winlen_s)]
            sep$min_pair_sep <- ps$min_pair_sep[match(ws, ps$winlen_s)]
        }
    }

    overview <- tibble::tibble(
        winlen_s = ws,
        samples = n_s,
        realised_s = n_s / fs,
        edge_loss_pct = pmin(100, 100 * (n_s - 1) / med_len),
        median_dba = vapply(
            ws,
            function(s) {
                stats::median(long$dba[long$winlen_s == s], na.rm = TRUE)
            },
            numeric(1)
        ),
        rank_cor_ref = unname(rank_cor[, as.character(ref_s)])
    ) |>
        dplyr::left_join(sep, by = "winlen_s") |>
        dplyr::mutate(is_ref = winlen_s == ref_s)
    names(overview)[names(overview) == "median_dba"] <- paste0(
        "median_",
        metric
    )

    if (verbose) {
        rlang::inform(paste0(
            "Overview (",
            metric,
            "; reference window = ",
            ref_s,
            " s):"
        ))
        print(overview, n = Inf, width = Inf)
    }

    plots <- NULL
    if (plot) {
        if (requireNamespace("ggplot2", quietly = TRUE)) {
            plots <- .plot_winlen(by_label, overview, ref_s, metric)
        } else {
            say("ggplot2 not installed; skipping plots.")
        }
    }

    list(
        overview = overview,
        by_label = by_label,
        pairs = pairs,
        rank_cor = rank_cor,
        data = long,
        plots = plots,
        metric = metric
    )
}

# ---- helpers -----------------------------------------------------------------

# .separability() (max(AUC, 1 - AUC)) is in utils_shared.R

# Kruskal-Wallis epsilon^2 (0-1) across labels, plus pairwise separability.
.separation <- function(d, min_n) {
    d <- d[!is.na(d$dba) & !is.na(d$label), ]
    cnt <- table(d$label)
    ok <- sort(names(cnt)[cnt >= min_n])
    d <- d[d$label %in% ok, ]
    if (length(ok) < 2) {
        return(list(eps2 = NA_real_, pairs = tibble::tibble()))
    }

    H <- unname(stats::kruskal.test(dba ~ label, data = d)$statistic)
    n <- nrow(d)
    eps2 <- H * (n + 1) / (n^2 - 1) # Tomczak & Tomczak (2014)

    pairs <- utils::combn(ok, 2, simplify = FALSE) |>
        purrr::map(function(p) {
            tibble::tibble(
                label_a = p[1],
                label_b = p[2],
                sep = .separability(
                    d$dba[d$label == p[1]],
                    d$dba[d$label == p[2]]
                )
            )
        }) |>
        purrr::list_rbind()
    list(eps2 = eps2, pairs = pairs)
}

.plot_winlen <- function(by_label, overview, ref_s, metric) {
    pal <- c(blue = "#0072B2", vermillion = "#D55E00", green = "#009E73")
    vref <- ggplot2::geom_vline(
        xintercept = ref_s,
        linetype = "dotted",
        colour = "black"
    )
    theme <- ggplot2::theme_bw()
    xs <- ggplot2::scale_x_continuous(name = "Smoothing window (s)")
    out <- list()

    if (!is.null(by_label)) {
        out$odba_by_label <- ggplot2::ggplot(
            by_label,
            ggplot2::aes(winlen_s, median)
        ) +
            ggplot2::geom_ribbon(
                ggplot2::aes(ymin = q25, ymax = q75),
                fill = pal[["blue"]],
                alpha = 0.2
            ) +
            ggplot2::geom_line(colour = pal[["blue"]]) +
            ggplot2::geom_point(colour = pal[["blue"]]) +
            vref +
            ggplot2::facet_wrap(~label, scales = "free_y") +
            xs +
            ggplot2::labs(
                y = paste0("Median ", metric, " (IQR shaded)"),
                title = paste0(
                    metric,
                    " versus smoothing window, by behaviour"
                ),
                subtitle = "Dotted line = reference window"
            ) +
            theme
    }

    sep_long <- overview |>
        dplyr::select(winlen_s, epsilon2, median_pair_sep, min_pair_sep) |>
        tidyr::pivot_longer(
            -winlen_s,
            names_to = "stat",
            values_to = "value"
        ) |>
        dplyr::mutate(
            stat = factor(
                stat,
                levels = c("epsilon2", "median_pair_sep", "min_pair_sep"),
                labels = c(
                    "Kruskal-Wallis epsilon-squared (all labels)",
                    "Median pairwise separability",
                    "Minimum pairwise separability"
                )
            )
        )
    if (any(!is.na(sep_long$value))) {
        out$separation <- ggplot2::ggplot(
            sep_long,
            ggplot2::aes(winlen_s, value)
        ) +
            ggplot2::geom_line(colour = pal[["vermillion"]]) +
            ggplot2::geom_point(colour = pal[["vermillion"]]) +
            vref +
            ggplot2::facet_wrap(~stat, ncol = 1, scales = "free_y") +
            xs +
            ggplot2::labs(
                y = NULL,
                title = paste0("Does ", metric, " still separate behaviours?"),
                subtitle = "Higher = better separation. Pairwise: 0.5 = none, 1 = perfect"
            ) +
            theme
    }

    st_long <- overview |>
        dplyr::select(winlen_s, rank_cor_ref, edge_loss_pct) |>
        tidyr::pivot_longer(
            -winlen_s,
            names_to = "stat",
            values_to = "value"
        ) |>
        dplyr::mutate(
            stat = factor(
                stat,
                levels = c("rank_cor_ref", "edge_loss_pct"),
                labels = c(
                    paste0("Spearman rho with the ", ref_s, " s window"),
                    "Share of a median bout lost to edge NAs (%)"
                )
            )
        )
    out$stability_cost <- ggplot2::ggplot(
        st_long,
        ggplot2::aes(winlen_s, value)
    ) +
        ggplot2::geom_line(colour = pal[["green"]]) +
        ggplot2::geom_point(colour = pal[["green"]]) +
        vref +
        ggplot2::facet_wrap(~stat, ncol = 1, scales = "free_y") +
        xs +
        ggplot2::labs(
            y = NULL,
            title = "Stability and cost of the window",
            subtitle = "Rank agreement of bouts with the reference, and data lost at the bout edges"
        ) +
        theme
    out
}
