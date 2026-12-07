# feature_costs.R ---------------------------------------------------------------
# What does each feature cost to compute? Two answers, because time in R on a
# laptop is only a proxy for a tag's microcontroller:
#
#   feature_costs(tsbl, ...)   MEASURED: time per window for each feature set
#                              (median of `reps` runs on a sample of windows),
#                              and per feature (that time / its features).
#   .onboard_class()           WHAT IT NEEDS ON A TAG, per feature (also in
#                              select_features()$selected$onboard):
#     running       updated sample by sample, nothing stored: mean, sd, min,
#                   max, skew, kurtosis, correlation, lag-1 autocorrelation,
#                   trend, mean amplitude, per-sample angles (pitch, roll,
#                   inclination, azimuth), vector magnitude statistics.
#     short_buffer  a running mean over a short window (winlen_dba): ODBA,
#                   VeDBA and the other dynamic-acceleration features.
#     full_window   the whole window must be stored (and usually sorted):
#                   quantiles, median, mean crossings.
#     fft           a Fourier transform of the stored window: frequency
#                   features (dominant frequency, spectral entropy, ...).
#     wavelet       15 wavelet convolutions of the stored window (heavier than
#                   one FFT).
#     catch22       a suite of 22 time-series algorithms; the heaviest.
# Ordered from cheapest to most expensive. Trig functions (angles) and square
# roots (magnitudes) cost a little more per sample but still need no storage.
#
# Caveat on the measured times: each run includes a fixed cost of splitting the
# data into windows, the same for every set, so sets with few features look
# expensive per feature. Compare sets with each other on the same machine.

.onboard_levels <- c("running", "short_buffer", "full_window", "fft", "wavelet", "catch22")

.onboard_class <- function(family, feature) {
  out <- dplyr::case_when(
    family == "catch22" ~ "catch22",
    family == "wavelet" ~ "wavelet",
    family == "freq" ~ "fft",
    family == "dba" & feature == "vecmag_mean" ~ "running",
    family == "dba" ~ "short_buffer",
    family == "stat" & feature %in% c("q25", "q50", "q75") ~ "full_window",
    family == "seq" & feature == "mean_crossings" ~ "full_window",
    family %in% c("stat", "seq", "pair", "orient", "vec") ~ "running",
    TRUE ~ NA_character_
  )
  out
}

#' Measure the cost of each feature set
#'
#' @param tsbl        Windowed tsibble (as for calc_features()).
#' @param cols        Columns to compute features on (tidyselect, as
#'                    calc_features()).
#' @param feature_set Sets to time (default: every set in feature_sets()).
#' @param n_bouts     Windows to time on, sampled evenly across individuals.
#' @param reps        Repeats per set (median is reported).
#' @param id_col      Individual column.
#' @param seed        Random seed.
#' @param ...         Passed to calc_features() (sensors, fs, winlen_dba_s,
#'                    catch24, ...).
#' @return Tibble, one row per set: feature_set, n_features, ms_per_window,
#'         us_per_feature_window (microseconds per feature per window), and the
#'         count of its features in each on-board class. Cheapest first.
feature_costs <- function(tsbl, cols, feature_set = NULL, n_bouts = 200, reps = 3, id_col = "id",
                          seed = 123, ...) {
  set.seed(seed)
  sets <- feature_set %||% unique(feature_sets()$feature_set)
  key <- tibble::as_tibble(tsbl) |> dplyr::distinct(.data[[id_col]], .data$bout)
  if (nrow(key) > n_bouts) key <- .sample_by_id(key, id_col, n_bouts)
  smp <- dplyr::semi_join(tsbl, key, by = c(id_col, "bout"))
  nb <- nrow(key)
  cols <- rlang::enquo(cols)
  res <- lapply(sets, function(s) {
    out <- NULL
    tm <- vapply(seq_len(reps), function(r) {
      t <- system.time(out <<- tryCatch(
        suppressWarnings(suppressMessages(calc_features(smp, !!cols, feature_set = s, verbose = FALSE, ...))),
        error = function(e) e
      ))[["elapsed"]]
      t
    }, numeric(1))
    if (inherits(out, "error")) {
      rlang::inform(paste0("Skipped ", s, ": ", conditionMessage(out)))
      return(NULL)
    }
    fcols <- names(out)[lengths(regmatches(names(out), gregexpr("__", names(out), fixed = TRUE))) == 2]
    parts <- strsplit(fcols, "__", fixed = TRUE)
    cls <- .onboard_class(vapply(parts, `[`, character(1), 1), vapply(parts, `[`, character(1), 3))
    cnt <- as.list(table(factor(cls, levels = .onboard_levels)))
    ms <- stats::median(tm) / nb * 1000
    dplyr::bind_cols(tibble::tibble(feature_set = s, n_features = length(fcols), ms_per_window = ms,
                                    us_per_feature_window = ms * 1000 / length(fcols)),
                     tibble::as_tibble(cnt))
  })
  out <- dplyr::bind_rows(res)
  out <- out[order(out$ms_per_window), ]
  attr(out, "n_bouts") <- nb
  attr(out, "reps") <- reps
  out
}

#' Plot feature_costs(): time per window per set, coloured by what the set
#' needs on a tag (its most demanding feature)
#'
#' @param costs Output of feature_costs().
#' @param title Optional title.
plot_feature_costs <- function(costs, title = NULL) {
  lv <- .onboard_levels
  worst <- apply(as.matrix(costs[lv]), 1, function(r) { w <- which(r > 0); if (length(w)) lv[max(w)] else NA })
  costs$needs <- factor(worst, levels = lv)
  ggplot2::ggplot(costs, ggplot2::aes(stats::reorder(.data$feature_set, .data$ms_per_window), .data$ms_per_window,
                                      fill = .data$needs)) +
    ggplot2::geom_col() +
    ggplot2::geom_text(ggplot2::aes(label = paste0(.data$n_features, " f")), hjust = -0.15, size = 3) +
    ggplot2::coord_flip() +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.15))) +
    ggplot2::scale_fill_viridis_d(name = "Most demanding\non a tag", drop = FALSE, end = 0.95) +
    ggplot2::labs(x = NULL, y = "Milliseconds per window (R, this computer)",
                  title = title %||% "What does each feature set cost?",
                  subtitle = paste0("Median of ", attr(costs, "reps"), " runs on ", attr(costs, "n_bouts"),
                                    " windows. 'f' = number of features. Includes a fixed per-run overhead.")) +
    ggplot2::theme_bw()
}
