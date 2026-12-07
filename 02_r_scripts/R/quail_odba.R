# quail_odba.R -------------------------------------------------------------------
# Turn the Druid ODBA records (one value per tag epoch, epochs of 1-60 min that
# change with battery and settings) into regular grids cut into fixed bouts,
# in the same tidy tsibble format as the accelerometer datasets.
#
#   odba_to_grid()   average the native values onto a regular grid (e.g. 30 min)
#   grid_to_bouts()  cut the grid into clock-aligned bouts (e.g. one day) and
#                    keep complete bouts only
#
# Grid: a bin's value is the mean of the native values recorded in it, using
# only native epochs no longer than the grid (1-min data can be averaged up to
# 10 or 30 min; 30-min data are never split down). As in stubble_quail's
# bin_odba(), coverage = share of the bin the native values cover.
#
# Short gaps: tags now and then skip a reading (a 60-min gap in a 30-min
# record), and one missing value would drop a whole day bout. Gaps of up to
# `max_fill` consecutive grid steps are filled by linear interpolation between
# the neighbouring values (`filled` = TRUE, coverage = 0); longer gaps are left
# and split bouts. Set max_fill = 0 for no filling.
#
# Bouts are aligned to a fixed clock, `bout_tz` (default AEST, UTC+10, all
# year): a day bout runs 00:00-24:00 AEST, a 6-h bout 00-06, 06-12, ... AEST,
# and a 1-h bout on the hour. A fixed offset (no daylight saving) keeps every
# day 24 h long, so every day bout has the same number of values.

#' Average native ODBA values onto a regular grid
#'
#' @param odba        Native ODBA: id, time (UTC POSIXct), odba, epoch_min,
#'                    plus any per-record context (e.g. sun_alt, model).
#' @param grid_min    Grid spacing in minutes (must divide 60 or be a multiple of 60).
#' @param min_coverage Keep bins whose native values cover at least this share
#'                    of the bin (1 = no missing epochs).
#' @param max_fill    Fill gaps of up to this many consecutive grid steps by
#'                    linear interpolation (0 = none).
#' @param ids         Optional individuals to keep.
#' @return A tibble: id, time (bin start, UTC), odba, odba_max, n_epochs,
#'   epoch_min (native), coverage, filled, model, sun_alt, lon, lat. Empty if
#'   no individual has native epochs this fine.
odba_to_grid <- function(odba, grid_min, min_coverage = 0.8, max_fill = 2, ids = NULL) {
  if (!is.null(ids)) odba <- dplyr::filter(odba, .data$id %in% ids)
  fine <- dplyr::filter(odba, !is.na(.data$epoch_min), .data$epoch_min <= grid_min)
  n_coarse <- sum(!is.na(odba$epoch_min) & odba$epoch_min > grid_min)
  if (n_coarse) {
    rlang::inform(paste0(format(n_coarse, big.mark = ","), " native value(s) with epochs longer than ",
                         grid_min, " min left out of the ", grid_min, "-min grid."))
  }
  if (!nrow(fine)) return(tibble::tibble())
  fine |>
    dplyr::mutate(time = lubridate::floor_date(.data$time, paste(grid_min, "mins"))) |>
    dplyr::summarise(
      .by = c("id", "time"),
      n_epochs = dplyr::n(),
      epoch_min = stats::median(.data$epoch_min),
      odba_max = max(.data$odba),
      odba = mean(.data$odba),
      model = dplyr::first(.data$model),
      sun_alt = mean(.data$sun_alt),
      lon = mean(.data$lon),
      lat = mean(.data$lat)
    ) |>
    dplyr::mutate(coverage = pmin(.data$n_epochs * .data$epoch_min / grid_min, 1)) |>
    dplyr::filter(.data$coverage >= min_coverage) |>
    dplyr::arrange(.data$id, .data$time) |>
    .fill_short_gaps(grid_min, max_fill) |>
    dplyr::relocate("odba", .after = "time")
}

# Fill runs of <= max_fill missing grid steps (per individual) by linear
# interpolation; longer gaps stay missing.
.fill_short_gaps <- function(g, grid_min, max_fill) {
  g$filled <- FALSE
  if (max_fill < 1 || !nrow(g)) return(g)
  step <- grid_min * 60
  out <- lapply(split(g, g$id), function(x) {
    dt <- diff(as.numeric(x$time)) / step - 1          # missing steps before each next value
    gaps <- which(dt >= 1 & dt <= max_fill)
    if (!length(gaps)) return(x)
    new_t <- do.call(c, lapply(gaps, function(i) x$time[i] + step * seq_len(dt[i])))
    add <- tibble::tibble(id = x$id[1], time = new_t, filled = TRUE, n_epochs = 0L, coverage = 0)
    y <- dplyr::bind_rows(x, add) |> dplyr::arrange(.data$time)
    tn <- as.numeric(y$time); ok <- !y$filled
    for (v in c("odba", "sun_alt", "lon", "lat")) y[[v]][!ok] <- stats::approx(tn[ok], y[[v]][ok], tn[!ok])$y
    y$odba_max[!ok] <- y$odba[!ok]
    tidyr::fill(y, "epoch_min", "model", .direction = "down")
  })
  g <- dplyr::bind_rows(out)
  rlang::inform(paste0(sum(g$filled), " grid value(s) in gaps of <= ", max_fill,
                       " step(s) filled by interpolation (column `filled`)."))
  g
}

#' Cut a regular ODBA grid into complete, clock-aligned bouts
#'
#' @param grid     Output of odba_to_grid().
#' @param grid_min The grid spacing (minutes).
#' @param bout_h   Bout length in hours; must divide 24 (1, 2, 3, 4, 6, 8, 12, 24).
#' @param bout_tz  Clock the bouts are aligned to (default AEST without
#'                 daylight saving).
#' @return A tsibble, key = c(id, bout), index = time (UTC), with
#'   sample_in_bout, bout_start (bout_tz), date (bout_tz) and the grid's
#'   columns. `bout` counts each individual's complete bouts in time order.
grid_to_bouts <- function(grid, grid_min, bout_h, bout_tz = "Etc/GMT-10") {
  if (!(24 %% bout_h == 0)) rlang::abort("`bout_h` must divide 24 (1, 2, 3, 4, 6, 8, 12 or 24).")
  n_per <- bout_h * 60 / grid_min
  if (n_per != round(n_per)) rlang::abort("`bout_h` must be a whole number of grid steps.")
  if (!nrow(grid)) rlang::abort("Empty grid: no individual has native epochs this fine.")
  unit <- if (bout_h == 24) "day" else paste(bout_h, "hours")
  b <- grid |>
    dplyr::mutate(
      bout_start = lubridate::floor_date(lubridate::with_tz(.data$time, bout_tz), unit),
      date = as.Date(.data$bout_start, tz = bout_tz)
    ) |>
    dplyr::mutate(.by = c("id", "bout_start"), n_in_bout = dplyr::n())
  n_all <- dplyr::n_distinct(b$id, b$bout_start)
  b <- dplyr::filter(b, .data$n_in_bout == n_per)
  kept <- dplyr::n_distinct(b$id, b$bout_start)
  rlang::inform(paste0(kept, " complete ", bout_h, "-h bouts (", n_per, " values of ", grid_min,
                       " min) kept; ", n_all - kept, " incomplete bouts dropped."))
  b |>
    dplyr::mutate(.by = c("id", "bout_start"), n_filled = sum(.data$filled)) |>
    dplyr::arrange(.data$id, .data$time) |>
    dplyr::mutate(.by = "id", bout = dplyr::consecutive_id(.data$bout_start)) |>
    dplyr::mutate(.by = c("id", "bout"), sample_in_bout = dplyr::row_number()) |>
    dplyr::select(-"n_in_bout") |>
    dplyr::relocate("id", "bout", "time", "sample_in_bout", "odba", "bout_start", "date") |>
    tsibble::as_tsibble(key = c("id", "bout"), index = "time")
}

#' Day / twilight / night for each bout, from the mean sun altitude
#'
#' > 0 degrees = day, < -6 (civil twilight) = night, in between = twilight.
#' For day-long bouts this is always mixed, so it's set to "24 h".
add_diel <- function(tsbl, bout_h) {
  if (bout_h >= 24) return(dplyr::mutate(tsbl, diel = "24 h"))
  tsbl |>
    tsibble::group_by_key() |>
    dplyr::mutate(diel = {
      s <- mean(.data$sun_alt, na.rm = TRUE)
      if (is.na(s)) NA_character_ else if (s > 0) "day" else if (s < -6) "night" else "twilight"
    }) |>
    dplyr::ungroup()
}
