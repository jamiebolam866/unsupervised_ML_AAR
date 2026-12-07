# segment_bouts.R --------------------------------------------------------------
# Turns a raw, unsegmented sensor stream (one row per sample, a real `time`
# column, id, optionally a behaviour `label`) into the same bout-tsibble shape
# as vultures_tsbl: key = c(id, bout), index = sample_in_bout. Two functions:
#
#   add_segments()  finds CONTIGUOUS RUNS per individual: a new run starts
#                   whenever there's a time gap of at least `min_gap_s`, or
#                   (if a label column is used) the label changes -- including
#                   to/from NA, which counts as its own run. Runs are whatever
#                   length they naturally are; nothing is fixed-length yet.
#                   Adds a `segment` column (restarts at 1 per individual, for
#                   readability when used standalone) and returns the data
#                   GROUPED by (id, segment).
#
#   make_bouts()    chops each contiguous run into FIXED-length bouts (`nrow`
#                   samples, or `duration_s` seconds via `fs`), drops any
#                   leftover partial bout, and returns a tsibble with `bout`
#                   (ONE running count across the whole output), `sample_in_bout`
#                   (position within the bout), `t_in_bout` (actual elapsed
#                   time since the bout's first sample -- not an idealised
#                   1/fs grid, since real timestamps are available), and a
#                   `segment` column (which contiguous run the bout came from
#                   -- the same leakage-avoidance signal we found in the
#                   vultures data: bouts from the same segment are
#                   near-duplicates, so split train/test by segment or
#                   individual, not by bout).
#
# Respects whatever grouping the data already carries: make_bouts() always
# adds `id_col` to the grouping if it's not already there, but otherwise uses
# exactly what it's given. This is how label-awareness is opted into, with no
# `label` argument on make_bouts() itself and no cost to using it on
# unlabelled data:
#   raw |> add_segments(min_gap_s = 5, label_col = "label") |> make_bouts(...)
#     -- bouts never straddle a label change (or a gap)
#   raw |> make_bouts(min_gap_s = 5, ...)
#     -- label ignored entirely; bouts only respect id and time gaps
# make_bouts() ALWAYS does its own gap check too (using its own `min_gap_s`,
# which need not match add_segments()'s), so it's safe even called directly,
# without add_segments(), on a stream that has real gaps in it.
#
# `time` can be POSIXct (full date-time), hms/difftime (time-of-day only, as
# in the cats dataset), or plain numeric seconds. A POSIXct column handles a
# recording that spans midnight correctly with no special handling needed --
# it's just a continuous timeline, midnight isn't special to it. A bare
# time-of-day (hms) column cannot resolve that (there is no date to say which
# day), so if time appears to run backwards, that's an error asking for a full
# date-time column instead, rather than silently guessing.
#
# Requires: dplyr (>= 1.1.0, for .by/pick), vctrs, rlang, tsibble.

# Per-individual (or per-existing-group) run id: starts a new run wherever the
# gap to the previous sample is >= min_gap_s, or (if label given) label changes.
# Assumes time_s is already known to be non-decreasing (see .enforce_time_order()
# below, which checks this BEFORE any sorting happens) -- the check here is
# just defense in depth for direct callers.
.mark_runs <- function(time_s, min_gap_s, label = NULL) {
    n <- length(time_s)
    if (n == 0) {
        return(integer(0))
    }
    dt <- diff(time_s)
    if (any(dt < 0)) {
        rlang::abort(
            "Time goes backwards -- .mark_runs() requires already-sorted, monotonic input."
        )
    }
    run_break <- c(TRUE, dt >= min_gap_s)
    if (!is.null(label)) {
        run_break <- run_break |
            c(FALSE, diff(dplyr::consecutive_id(label)) > 0)
    }
    cumsum(run_break)
}

# Seconds, from POSIXct, hms/difftime, or plain numeric.
.time_to_seconds <- function(x) {
    if (inherits(x, "POSIXct")) {
        return(as.numeric(x))
    }
    if (inherits(x, "difftime")) {
        return(as.numeric(x, units = "secs"))
    }
    if (is.numeric(x)) {
        return(x)
    }
    rlang::abort(
        "`time` must be POSIXct, hms/difftime, or plain numeric seconds."
    )
}

# Checks monotonicity of time WITHIN each id_col group, in the ROW ORDER
# `data` WAS GIVEN IN -- crucially, BEFORE any sorting, since sorting would
# silently "fix" the exact problem this is meant to catch (and would be
# actively wrong for a genuine day-rollover in a bare time-of-day column: it
# would put the post-midnight rows before the pre-midnight rows of the same
# continuous recording). Errors clearly if time ever decreases; otherwise
# returns `data`, ungrouped, sorted by (id_col, time_col), with a `..t_s..`
# column (time in seconds) added for callers to reuse.
.enforce_time_order <- function(data, id_col, time_col) {
    data <- dplyr::ungroup(data)
    data$..t_s.. <- .time_to_seconds(data[[time_col]])
    dt <- data |>
        dplyr::mutate(
            ..dt.. = ..t_s.. - dplyr::lag(..t_s..),
            .by = dplyr::all_of(id_col)
        ) |>
        dplyr::pull(..dt..)
    if (any(dt < 0, na.rm = TRUE)) {
        rlang::abort(c(
            "Time goes backwards within an individual's data (checked in the row order given, before any sorting).",
            i = "Rows must already be in increasing time order within each individual.",
            i = "If this is a genuine day-boundary crossing, supply a full date-time (POSIXct) column, not a bare time-of-day (hms) column -- a bare time-of-day has no way to tell a real gap from a day rollover."
        ))
    }
    dplyr::arrange(data, dplyr::across(dplyr::all_of(c(id_col, time_col))))
}

.check_min_gap_s <- function(min_gap_s) {
    if (
        missing(min_gap_s) ||
            is.null(min_gap_s) ||
            !is.numeric(min_gap_s) ||
            length(min_gap_s) != 1 ||
            is.na(min_gap_s) ||
            min_gap_s <= 0
    ) {
        rlang::abort(c(
            "`min_gap_s` is required.",
            i = "The minimum time gap (seconds) between consecutive samples that marks a new run -- any gap this size or larger starts a new one."
        ))
    }
}

#' Find contiguous recording runs per individual
#'
#' @param data      A data frame/tibble with (at least) `id_col` and `time_col`.
#' @param min_gap_s Required. Minimum time gap, in seconds, between consecutive
#'                  samples that counts as a break between runs.
#' @param id_col    Name of the individual-identifier column.
#' @param time_col  Name of the time column (POSIXct, hms/difftime, or numeric
#'                  seconds).
#' @param label_col Name of a behaviour-label column. If present, a label
#'                  change (including to/from NA) also breaks a run. Set to
#'                  NULL to ignore label even if the column exists; if the
#'                  named column doesn't exist, it's skipped automatically
#'                  (with a message) -- segmentation still works, on time
#'                  gaps alone.
#' @param verbose   Print progress messages.
#'
#' @return `data`, sorted by (id_col, time_col), with a `segment` column
#'   (restarts at 1 per individual), returned GROUPED by (id_col, segment) so
#'   it flows straight into make_bouts().
#' @examples
#' cats |> add_segments(min_gap_s = 5, label_col = "label")
add_segments <- function(
    data,
    min_gap_s,
    id_col = "id",
    time_col = "time",
    label_col = "label",
    verbose = TRUE
) {
    say <- function(...) if (verbose) rlang::inform(paste0(...))

    if (!is.data.frame(data)) {
        rlang::abort("`data` must be a data frame/tibble.")
    }
    .check_min_gap_s(min_gap_s)
    missing_cols <- setdiff(c(id_col, time_col), names(data))
    if (length(missing_cols)) {
        rlang::abort(paste0(
            "Column(s) not found: ",
            paste(missing_cols, collapse = ", ")
        ))
    }
    if ("segment" %in% names(data)) {
        rlang::abort(
            "`data` already has a `segment` column; rename or remove it first."
        )
    }

    use_label <- !is.null(label_col) && label_col %in% names(data)
    if (!is.null(label_col) && !use_label) {
        say("No `", label_col, "` column found; segmenting on time gaps only.")
    }

    df <- .enforce_time_order(data, id_col, time_col)

    df <- df |>
        dplyr::mutate(
            segment = .mark_runs(
                ..t_s..,
                min_gap_s,
                if (use_label) .data[[label_col]] else NULL
            ),
            .by = dplyr::all_of(id_col)
        ) |>
        dplyr::select(-..t_s..)

    n_seg <- dplyr::n_distinct(df[c(id_col, "segment")])
    say(
        format(n_seg, big.mark = ","),
        " contiguous run(s) found across ",
        format(dplyr::n_distinct(df[id_col]), big.mark = ","),
        " individual(s)."
    )

    dplyr::group_by(df, dplyr::across(dplyr::all_of(c(id_col, "segment"))))
}

#' Chop contiguous runs into fixed-length bouts, as a tsibble
#'
#' Respects any existing grouping on `data` (e.g. from add_segments()); always
#' adds `id_col` to the grouping if it isn't already there. Also always does
#' its own time-gap check within each such group, so it's safe to call
#' directly (without add_segments()) on a stream that may contain real gaps.
#'
#' @param data       A data frame/tibble, optionally grouped (e.g. by
#'                   add_segments()). Must have `id_col` and `time_col`.
#' @param min_gap_s  Required. As in add_segments() -- this function's OWN
#'                   safety check; it need not match a `min_gap_s` used
#'                   upstream in add_segments().
#' @param nrow       Bout length in samples. Give this or `duration_s`, not
#'                   both.
#' @param duration_s Bout length in seconds. Needs `fs`; converted to samples
#'                   as `round(duration_s * fs)`.
#' @param fs         Sampling rate in Hz, required with `duration_s`.
#' @param id_col     Name of the individual-identifier column.
#' @param time_col   Name of the time column (POSIXct, hms/difftime, or
#'                   numeric seconds). Kept in the output alongside the
#'                   derived `t_in_bout`.
#' @param verbose    Print progress messages.
#'
#' @return A tsibble, key = c(id_col, "bout"), index = "sample_in_bout", with
#'   columns id, bout (one running count across the WHOLE output),
#'   sample_in_bout, t_in_bout (actual elapsed time since the bout's first
#'   sample), segment (which contiguous run the bout came from), the original
#'   `time_col`, and every other original column carried through unchanged.
#'   Any leftover partial bout at the end of a run is dropped.
#' @examples
#' cats |> add_segments(min_gap_s = 5, label_col = "label") |>
#'   make_bouts(min_gap_s = 5, duration_s = 2, fs = 25)
#' cats |> make_bouts(min_gap_s = 5, nrow = 100)   # label ignored entirely
make_bouts <- function(
    data,
    min_gap_s,
    nrow = NULL,
    duration_s = NULL,
    fs = NULL,
    id_col = "id",
    time_col = "time",
    verbose = TRUE
) {
    say <- function(...) if (verbose) rlang::inform(paste0(...))

    if (!is.data.frame(data)) {
        rlang::abort("`data` must be a data frame/tibble.")
    }
    .check_min_gap_s(min_gap_s)
    missing_cols <- setdiff(c(id_col, time_col), names(data))
    if (length(missing_cols)) {
        rlang::abort(paste0(
            "Column(s) not found: ",
            paste(missing_cols, collapse = ", ")
        ))
    }
    # `segment` is allowed to already exist (it's how add_segments() output flows
    # in) and is recomputed/overwritten below; the others never are.
    clash <- intersect(c("bout", "sample_in_bout", "t_in_bout"), names(data))
    if (length(clash)) {
        rlang::abort(paste0(
            "`data` already has column(s) this function creates: ",
            paste(clash, collapse = ", "),
            "; rename or remove them first."
        ))
    }

    if (is.null(nrow) && is.null(duration_s)) {
        rlang::abort(
            "Give either `nrow` (samples per bout) or `duration_s` (+ `fs`)."
        )
    }
    if (!is.null(nrow) && !is.null(duration_s)) {
        rlang::abort("Give either `nrow` or `duration_s`, not both.")
    }
    if (!is.null(duration_s)) {
        if (
            is.null(fs) ||
                !is.numeric(fs) ||
                length(fs) != 1 ||
                is.na(fs) ||
                fs <= 0
        ) {
            rlang::abort("`duration_s` needs `fs`, the sampling rate in Hz.")
        }
        target_n <- round(duration_s * fs)
        say(
            "Bout length: ",
            target_n,
            " samples (",
            round(target_n / fs, 2),
            "s at ",
            fs,
            " Hz; requested ",
            duration_s,
            "s)."
        )
    } else {
        if (
            !is.numeric(nrow) ||
                length(nrow) != 1 ||
                is.na(nrow) ||
                nrow != round(nrow)
        ) {
            rlang::abort("`nrow` must be a single whole number of samples.")
        }
        target_n <- nrow
        say("Bout length: ", target_n, " samples.")
    }
    if (target_n < 2) {
        rlang::abort("The bout length must resolve to at least 2 samples.")
    }
    target_n <- as.integer(target_n)

    base_groups <- dplyr::group_vars(data)
    groups <- union(base_groups, id_col)

    df <- .enforce_time_order(data, id_col, time_col)

    # own gap check, within whatever grouping already exists (id, plus segment if present)
    df <- df |>
        dplyr::mutate(
            ..gap_id.. = .mark_runs(..t_s.., min_gap_s),
            .by = dplyr::all_of(groups)
        )

    atomic <- union(groups, "..gap_id..")
    n_runs_before <- nrow(dplyr::distinct(df[atomic]))

    # chop each atomic contiguous run into fixed-length blocks; drop the remainder
    df <- df |>
        dplyr::mutate(
            ..pos.. = seq_len(dplyr::n()),
            ..local_bout.. = ((..pos.. - 1L) %/% target_n) + 1L,
            sample_in_bout = ((..pos.. - 1L) %% target_n) + 1L,
            ..n_full.. = dplyr::n() %/% target_n,
            .by = dplyr::all_of(atomic)
        ) |>
        dplyr::filter(..local_bout.. <= ..n_full..)

    n_dropped <- nrow(data) - nrow(df)
    if (n_dropped > 0) {
        say(
            format(n_dropped, big.mark = ","),
            " row(s) dropped as leftover partial bout(s)."
        )
    }
    if (nrow(df) == 0) {
        rlang::abort(
            "No complete bouts of that length were found (every run was shorter than one bout)."
        )
    }

    bout_key <- union(atomic, "..local_bout..")

    df <- df |>
        dplyr::mutate(
            t_in_bout = ..t_s.. - ..t_s..[1],
            .by = dplyr::all_of(bout_key)
        ) |>
        dplyr::mutate(
            bout = vctrs::vec_group_id(dplyr::pick(dplyr::all_of(bout_key))),
            segment = vctrs::vec_group_id(dplyr::pick(dplyr::all_of(atomic)))
        ) |>
        dplyr::select(
            -dplyr::any_of(c(
                "..t_s..",
                "..gap_id..",
                "..pos..",
                "..local_bout..",
                "..n_full.."
            ))
        )

    n_bouts <- dplyr::n_distinct(df$bout)
    n_dropped_runs <- n_runs_before - dplyr::n_distinct(df$segment)
    if (n_dropped_runs > 0) {
        say(
            format(n_dropped_runs, big.mark = ","),
            " contiguous run(s) were entirely shorter than one bout and were dropped."
        )
    }
    say(
        "Result: ",
        format(n_bouts, big.mark = ","),
        " bout(s), ",
        format(nrow(df), big.mark = ","),
        " rows."
    )

    df <- df |>
        dplyr::relocate(
            dplyr::all_of(id_col),
            bout,
            sample_in_bout,
            t_in_bout,
            segment,
            dplyr::all_of(time_col)
        )

    out <- tsibble::as_tsibble(
        df,
        key = tidyselect::all_of(c(id_col, "bout")),
        index = "sample_in_bout"
    )
    if (any(tsibble::has_gaps(out)$.gaps)) {
        rlang::warn(
            "Unexpected gaps in the resulting tsibble -- please report this; the result may not be safe to use as-is."
        )
    }
    out
}
