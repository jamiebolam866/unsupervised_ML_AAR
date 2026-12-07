# plot_signal.R ---------------------------------------------------------------
# One entry point for interactive dygraph views of a tidy sensor tsibble
# (id, bout, <index>, acc_x, acc_y, acc_z, attachment, label, ...).
#
# Requires: tsibble, tibble, tidyselect, rlang, purrr, xts, dygraphs
#
# Three views, chosen with `mode`:
#   "time"        one individual, chosen streams over time
#   "behaviours"  one individual, data arranged by behaviour, one dyEvent per
#                 behaviour (unlabelled rows go in their own NA bucket, last)
#   "individuals" one behaviour, every individual with that label, one dyEvent
#                 per individual
#
# x-axis rules
#   * "time" mode + a real clock index (POSIXct/Date): the timestamp.
#   * Otherwise (no clock, or any mode that rearranges the data by label/id):
#     a stitched axis. Rows are ordered by the non-id key columns (e.g. bout)
#     and then the index (e.g. sample_in_bout), and laid end to end as
#     1, 2, 3, ... samples, or as seconds if `fs` is given. This is recorded
#     time only; gaps between bouts are not represented.
#
# Hover tooltip (modes "behaviours" and "individuals")
#   The legend's x-line shows the stitched position, the behaviour (or
#   individual) at that point, and where the point came from in the original
#   data (e.g. "bout 107, sample_in_bout 45", or the real timestamp).
#
# Colours: dyEvent lines and labels are black. Series use a colour-blind-safe
#   palette chosen to keep >= 3:1 contrast on a white background.
#
# Second grouping (`shade_by`), any mode
#   Pale background bands, one colour per value of a column (a cluster from
#   add_clusters(), label, attachment ...), with a colour key under the title
#   and the value in the hover text. Bands follow runs of consecutive rows
#   with the same value; on a clock axis they also break at recording gaps,
#   so a gap is never shaded. NA is left unshaded.
#   e.g. blocks = behaviours, shading = clusters:
#     plot_signal(x, acc_x:acc_z, mode = "behaviours", id = "202385",
#                 shade_by = "cluster_k5", fs = 20)
#   and a "clusters mode" is just label_col = "cluster_k5".
#
# Overviews (modes "behaviours" and "individuals")
#   bouts_per_block = n  draws at most n randomly chosen bouts per block (per
#                        behaviour, or per individual), in their original
#                        order: large patterns without hundreds of thousands
#                        of points. `seed` makes the choice repeatable.
#   arrange_by_shade     within each block, puts bouts with the same
#                        `shade_by` value next to each other (then original
#                        order), so each block reads as contiguous bands.

.series_cols <- c("#0072B2", "#D55E00", "#009E73", "#AA3377",
                  "#332288", "#999933", "#7A3B00")
.na_label    <- "NA (unlabelled)"

#' Interactive dygraph views of a tidy sensor tsibble
#'
#' @param data      A tsibble (see the tidy ACC format).
#' @param cols      The data streams to draw, as tidyselect: `acc_x`,
#'                  `c(acc_x, acc_y, acc_z)`, `acc_x:acc_z`,
#'                  `starts_with("acc_")`, or any other numeric column.
#' @param mode      `"time"`, `"behaviours"` or `"individuals"` (see above).
#' @param id        Individual to plot. Required for `"time"` and
#'                  `"behaviours"` unless the data hold a single individual.
#'                  In `"individuals"` mode it is an optional subset of ids.
#' @param behaviour A single label value. Required for `"individuals"` mode.
#'                  Use `NA` to view unlabelled rows.
#' @param fs        Sampling rate in Hz. Only used for stitched axes, where it
#'                  turns the sample counter into seconds.
#' @param id_col,label_col Names of the id and label columns. Any column that
#'                  is constant within bouts can serve as `label_col`, e.g. a
#'                  cluster column from add_clusters().
#' @param shade_by  Optional column name: shade the background by its values
#'                  (see the file header). Works in every mode.
#' @param bouts_per_block Optional: at most this many randomly chosen bouts per
#'                  block ("behaviours" and "individuals" modes).
#' @param arrange_by_shade Within each block, group bouts by their `shade_by`
#'                  value ("behaviours" and "individuals" modes).
#' @param seed      Seed for `bouts_per_block` sampling (NULL: no reseeding).
#' @param main      Plot title. A sensible default is built if `NULL`.
#'
#' @return A dygraphs htmlwidget.
#' @examples
#' plot_signal(vultures_tsbl, acc_x, id = "202367", fs = 20)
#' plot_signal(vultures_tsbl, c(acc_x, acc_y, acc_z),
#'             mode = "behaviours", id = "202367", fs = 20)
#' plot_signal(vultures_tsbl, acc_x:acc_z,
#'             mode = "individuals", behaviour = "Standing", fs = 20)
#' # with clusters (add_clusters() is in screen_features.R)
#' vult_cl <- add_clusters(vultures_tsbl, scr_vf, k = 5)
#' plot_signal(vult_cl, acc_x:acc_z, mode = "individuals", behaviour = "Standing",
#'             shade_by = "cluster_k5", bouts_per_block = 30,
#'             arrange_by_shade = TRUE, fs = 20)
#' plot_signal(vult_cl, acc_x:acc_z, mode = "behaviours", id = "202385",
#'             label_col = "cluster_k5", shade_by = "label", fs = 20)
plot_signal <- function(data,
                        cols,
                        mode      = c("time", "behaviours", "individuals"),
                        id        = NULL,
                        behaviour = NULL,
                        fs        = NULL,
                        id_col    = "id",
                        label_col = "label",
                        shade_by  = NULL,
                        bouts_per_block  = NULL,
                        arrange_by_shade = FALSE,
                        seed      = 1,
                        main      = NULL) {

  mode <- match.arg(mode)

  if (!tsibble::is_tsibble(data)) {
    rlang::abort("`data` must be a tsibble in the tidy sensor format.")
  }
  if (missing(cols)) {
    rlang::abort(c(
      "Say which data streams to plot.",
      i = "e.g. `cols = acc_x` or `cols = c(acc_x, acc_y, acc_z)`."
    ))
  }

  idx_col <- tsibble::index_var(data)
  keys    <- tsibble::key_vars(data)
  df      <- tibble::as_tibble(data)

  # ---- which streams ---------------------------------------------------------
  sig <- names(tidyselect::eval_select(rlang::enquo(cols), df))
  if (length(sig) == 0) rlang::abort("`cols` selected no columns.")
  bad <- sig[!vapply(df[sig], is.numeric, logical(1))]
  if (length(bad)) {
    rlang::abort(paste0("These `cols` are not numeric: ", paste(bad, collapse = ", ")))
  }

  # ---- column checks ---------------------------------------------------------
  if (!id_col %in% names(df)) {
    rlang::abort(paste0("No id column called `", id_col, "`. Set `id_col`."))
  }
  if (mode != "time" && !label_col %in% names(df)) {
    rlang::abort(paste0("Mode \"", mode, "\" needs a label column; `", label_col,
                        "` not found. Set `label_col`."))
  }
  if (!is.null(shade_by)) {
    if (!is.character(shade_by) || length(shade_by) != 1) {
      rlang::abort("`shade_by` must be a single column name, e.g. shade_by = \"cluster_k5\".")
    }
    if (!shade_by %in% names(df)) {
      rlang::abort(c(paste0("No column `", shade_by, "` to shade by."),
                     i = "For clusters, add one first: add_clusters(data, scr, k = 5)."))
    }
  }
  if (mode == "time" && (!is.null(bouts_per_block) || isTRUE(arrange_by_shade))) {
    rlang::abort(c("`bouts_per_block` and `arrange_by_shade` rearrange bouts, so they only apply to modes \"behaviours\" and \"individuals\".",
                   i = "To arrange one individual's bouts by cluster, use mode = \"behaviours\" with label_col = \"cluster_k5\"."))
  }
  if (isTRUE(arrange_by_shade) && is.null(shade_by)) {
    rlang::abort("`arrange_by_shade = TRUE` needs `shade_by`.")
  }
  if (!is.null(bouts_per_block) &&
      (!is.numeric(bouts_per_block) || length(bouts_per_block) != 1 || bouts_per_block < 1)) {
    rlang::abort("`bouts_per_block` must be a single number >= 1.")
  }

  has_clock <- inherits(df[[idx_col]], c("POSIXct", "Date"))
  ord       <- c(setdiff(keys, id_col), idx_col)  # within-individual ordering
  sort_rows <- function(d, ...) {
    d[do.call(order, c(list(...), unname(as.list(d[ord])))), , drop = FALSE]
  }

  blocks       <- NULL  # per-row block name, for dyEvent modes
  block_levels <- NULL  # block order along the x-axis

  # ---- build the data for each mode -----------------------------------------
  if (mode == "time") {
    id <- .pick_one_id(df, id, id_col)
    d  <- sort_rows(df[as.character(df[[id_col]]) == id, , drop = FALSE])
    default_main <- paste0("ID ", id)

  } else if (mode == "behaviours") {
    id  <- .pick_one_id(df, id, id_col)
    d   <- sort_rows(df[as.character(df[[id_col]]) == id, , drop = FALSE])
    lab <- as.character(d[[label_col]])

    known <- if (is.factor(d[[label_col]])) {
      levels(droplevels(d[[label_col]]))
    } else {
      sort(unique(lab[!is.na(lab)]))
    }
    block_levels <- c(known, if (anyNA(lab)) .na_label)
    blocks       <- ifelse(is.na(lab), .na_label, lab)

    o      <- order(match(blocks, block_levels))  # stable: keeps bout/sample order
    d      <- d[o, , drop = FALSE]
    blocks <- blocks[o]
    default_main <- paste0("ID ", id, " \u00b7 ",
                           if (length(block_levels) == 1) block_levels else "arranged by behaviour")

  } else {  # "individuals"
    if (length(behaviour) != 1) {
      labs <- unique(as.character(df[[label_col]]))
      rlang::abort(c(
        "Supply a single `behaviour` for mode \"individuals\".",
        i = paste0("Labels in the data: ",
                   paste(ifelse(is.na(labs), "NA", labs), collapse = ", "))
      ))
    }
    lab  <- df[[label_col]]
    keep <- if (is.na(behaviour)) {
      is.na(lab)
    } else {
      !is.na(lab) & as.character(lab) == as.character(behaviour)
    }
    d <- df[keep, , drop = FALSE]
    if (!is.null(id)) d <- d[as.character(d[[id_col]]) %in% as.character(id), , drop = FALSE]
    if (nrow(d) == 0) {
      rlang::abort("No rows match that `behaviour` (and `id`, if given).")
    }

    present      <- unique(as.character(d[[id_col]]))
    block_levels <- if (is.null(id)) sort(present) else intersect(as.character(id), present)
    d      <- sort_rows(d, match(as.character(d[[id_col]]), block_levels))
    blocks <- as.character(d[[id_col]])
    default_main <- paste0(if (label_col == "label") "Behaviour" else label_col, ": ",
                           if (is.na(behaviour)) "unlabelled" else behaviour,
                           " \u00b7 ",
                           if (length(block_levels) == 1) paste0("ID ", block_levels) else "all individuals")
  }

  if (nrow(d) == 0) rlang::abort("No rows to plot for that selection.")

  # ---- overviews: sample bouts per block, group by shade within blocks -------
  if (!is.null(blocks) && !is.null(bouts_per_block)) {
    bout_key <- do.call(paste, c(unname(as.list(d[keys])), sep = "\r"))
    if (!is.null(seed)) set.seed(seed)
    keep <- unlist(lapply(split(seq_along(bout_key), factor(blocks, levels = block_levels)), function(r) {
      u <- unique(bout_key[r])
      if (length(u) > bouts_per_block) u <- sample(u, bouts_per_block)
      r[bout_key[r] %in% u]
    }), use.names = FALSE)
    keep   <- sort(keep)                         # original order kept
    n_was  <- length(unique(bout_key))
    d      <- d[keep, , drop = FALSE]
    blocks <- blocks[keep]
    rlang::inform(paste0("Showing ", length(unique(bout_key[keep])), " of ", n_was,
                         " bouts (at most ", bouts_per_block, " per block)."))
  }
  if (!is.null(blocks) && isTRUE(arrange_by_shade)) {
    sv <- d[[shade_by]]
    sl <- .shade_levels(sv)
    o  <- order(match(blocks, block_levels), match(as.character(sv), sl), seq_along(blocks))
    d      <- d[o, , drop = FALSE]
    blocks <- blocks[o]
  }
  if (nrow(d) > 2e5) {
    rlang::inform(paste0(format(nrow(d), big.mark = ","),
                         " points; the dygraph may be slow to draw.",
                         if (is.null(bouts_per_block) && mode != "time") " Try `bouts_per_block`." else ""))
  }

  # ---- x-axis ----------------------------------------------------------------
  use_clock <- mode == "time" && has_clock
  if (use_clock) {
    x    <- d[[idx_col]]
    xlab <- "Time"
  } else {
    n    <- nrow(d)
    x    <- if (is.null(fs)) seq_len(n) else (seq_len(n) - 1) / fs
    xlab <- if (is.null(fs)) "Stitched sample" else "Stitched time (s)"
  }

  # ---- shading (second grouping) ---------------------------------------------
  shade <- NULL
  if (!is.null(shade_by)) {
    sv  <- d[[shade_by]]
    s   <- as.character(sv)
    # colours from ALL values in the data, so a value keeps its colour across
    # plots (cluster 3 is the same colour for every bird); key = values shown
    lev_all <- .shade_levels(df[[shade_by]])
    pal_all <- .shade_cols(length(lev_all))
    shown   <- lev_all %in% s
    lev <- lev_all[shown]; pal <- pal_all[shown]
    if (!length(lev)) rlang::inform(paste0("`", shade_by, "` is NA for every row shown; nothing to shade."))
    # runs of the same value, broken at block boundaries and (clock axis) gaps
    brk <- c(TRUE, s[-1] != s[-length(s)] | is.na(s[-1]) != is.na(s[-length(s)]))
    brk[is.na(brk)] <- TRUE
    if (!is.null(blocks)) brk <- brk | c(TRUE, blocks[-1] != blocks[-length(blocks)])
    gap <- rep(FALSE, length(x))
    if (use_clock && length(x) > 1) {
      dx  <- as.numeric(diff(x), units = "secs")
      gap <- c(FALSE, dx > 3 * stats::median(dx))
      brk <- brk | gap
    }
    st <- which(brk)
    en <- c(st[-1] - 1, length(x))
    # a band runs to the next row's x unless a gap follows, so bands touch
    nxt <- pmin(en + 1, length(x))
    to  <- x[ifelse(en < length(x) & !gap[nxt], nxt, en)]
    shade <- list(levels = lev, cols = pal,
                  runs = tibble::tibble(from = x[st], to = to, value = s[st]))
    shade$runs <- shade$runs[!is.na(shade$runs$value), ]
    if (nrow(shade$runs) > 5000) {
      rlang::inform(paste0(format(nrow(shade$runs), big.mark = ","),
                           " shaded bands; drawing may be slow (try `bouts_per_block` or `arrange_by_shade`)."))
    }
  }

  # ---- dygraph ---------------------------------------------------------------
  mat  <- as.matrix(d[sig])
  main <- main %||% default_main


  g <- if (use_clock) {
    dygraphs::dygraph(xts::xts(mat, order.by = x), main = main, xlab = xlab)
  } else {
    dygraphs::dygraph(data.frame(x = x, mat, check.names = FALSE),
                      main = main, xlab = xlab)
  }

  g <- g |>
    dygraphs::dyOptions(colors = rep_len(.series_cols, length(sig)),
                        useDataTimezone = use_clock) |>
    dygraphs::dyRangeSelector()

  if (!is.null(shade) && nrow(shade$runs)) {
    col_of <- stats::setNames(shade$cols, shade$levels)
    for (i in seq_len(nrow(shade$runs))) {
      g <- dygraphs::dyShading(g, from = shade$runs$from[i], to = shade$runs$to[i],
                               color = col_of[[shade$runs$value[i]]])
    }
  }

  # ---- dyEvent per block (behaviour or individual) ---------------------------
  if (!is.null(blocks)) {
    pos <- x[match(block_levels, blocks)]

    g <- purrr::reduce(
      seq_along(block_levels),
      function(g, i) {
        dygraphs::dyEvent(g, x = pos[i], label = block_levels[i],
                          labelLoc = "top", color = "black",
                          strokePattern = "dashed")
      },
      .init = g
    )

  }

  # Colour key for the shading, as a line of HTML above the chart
  if (!is.null(shade) && length(shade$levels)) {
    swatches <- lapply(seq_along(shade$levels), function(i) {
      htmltools::tags$span(shade$levels[i], style = paste0(
        "background:", shade$cols[i], ";padding:1px 8px;margin:0 3px;border-radius:3px;",
        "border:1px solid rgba(0,0,0,0.15)"))
    })
    key <- htmltools::div(style = "font:13px sans-serif;margin:2px 0 4px 60px",
                          paste0("Shaded by ", shade_by, ":"), swatches,
                          if (anyNA(d[[shade_by]])) htmltools::tags$span("(unshaded = NA)", style = "color:#666;margin-left:6px"))
    g <- htmlwidgets::prependContent(g, key)
  }

  # Hover text: position, block, shade value, and provenance in the original
  # data. rangePad keeps an event on the very first point off the axis edge.
  if (!is.null(blocks) || !is.null(shade)) {
    tip_levels <- if (is.null(blocks)) NULL else if (mode == "individuals") paste0("ID ", block_levels) else block_levels
    g <- dygraphs::dyAxis(
      g, "x", rangePad = 10,
      valueFormatter = .block_tooltip_js(
        d = d, ord = ord, blocks = blocks, block_levels = block_levels,
        tip_levels = tip_levels, fs = fs,
        shade = if (is.null(shade)) NULL else as.character(d[[shade_by]]),
        shade_name = shade_by, clock = use_clock
      )
    )
  }

  g
}

# ---- helpers -----------------------------------------------------------------

# JS x-axis valueFormatter for the legend. The per-row lookup tables are built
# once (closure) and indexed by row, so hovering stays cheap on large plots.
.block_tooltip_js <- function(d, ord, blocks, block_levels, tip_levels, fs,
                              shade = NULL, shade_name = NULL, clock = FALSE) {
  extra <- lapply(d[ord], function(v) {
    if (inherits(v, "POSIXct")) format(v, "%Y-%m-%d %H:%M:%OS2")
    else if (inherits(v, "Date")) format(v)
    else as.character(v)
  })
  meta <- list(
    extra  = extra,
    clock  = jsonlite::unbox(clock),
    pre    = jsonlite::unbox(if (is.null(fs)) "sample " else ""),
    suf    = jsonlite::unbox(if (is.null(fs)) "" else " s"),
    dp     = jsonlite::unbox(if (is.null(fs)) 0L else 2L)
  )
  if (!is.null(blocks)) {
    meta$levels <- tip_levels
    meta$block  <- match(blocks, block_levels) - 1L
  }
  if (!is.null(shade)) {
    shade[is.na(shade)] <- "NA"
    meta$shade <- shade
    meta$shade_name <- jsonlite::unbox(shade_name)
  }
  meta_json <- jsonlite::toJSON(meta, digits = NA, na = "string")

  htmlwidgets::JS(paste0(
    "(function() {",
    "  var m = ", meta_json, ";",
    "  var keys = Object.keys(m.extra);",
    "  return function(x, opts, seriesName, g, row, col) {",
    "    var parts = [];",
    "    if (!m.clock) parts.push(m.pre + (m.dp === 0 ? String(Math.round(x)) : Number(x).toFixed(m.dp)) + m.suf);",
    "    if (m.block) parts.push(m.levels[m.block[row]]);",
    "    if (m.shade) parts.push(m.shade_name + ' ' + m.shade[row]);",
    "    var where = keys.map(function(k) { return k + ' ' + m.extra[k][row]; }).join(', ');",
    "    if (where) parts.push(where);",
    "    return parts.join(' \\u00b7 ');",
    "  };",
    "})()"
  ))
}

# Values to shade, in display order: factor levels, else sorted unique values.
.shade_levels <- function(v) {
  if (is.factor(v)) return(levels(v))
  u <- unique(v[!is.na(v)])
  if (is.numeric(u)) as.character(sort(u)) else sort(as.character(u))
}

# Pale fills (behind the saturated series colours): ColorBrewer Set3-like
# pastels, semi-transparent so the gridlines still show.
.shade_cols <- function(n) {
  base <- c("#8DD3C7", "#FFFFB3", "#BEBADA", "#FB8072", "#80B1D3", "#FDB462",
            "#B3DE69", "#FCCDE5", "#D9D9D9", "#BC80BD", "#CCEBC5", "#FFED6F")
  cols <- if (n <= length(base)) base[seq_len(n)] else grDevices::hcl.colors(n, "Set 3")
  rgb <- grDevices::col2rgb(cols)
  sprintf("rgba(%d,%d,%d,0.45)", rgb[1, ], rgb[2, ], rgb[3, ])
}

.pick_one_id <- function(df, id, id_col) {
  ids <- unique(as.character(df[[id_col]]))
  shown <- paste0(paste(utils::head(ids, 10), collapse = ", "),
                  if (length(ids) > 10) ", ..." else "")
  if (is.null(id)) {
    if (length(ids) == 1) return(ids)
    rlang::abort(c("Please supply `id`.", i = paste0("Available: ", shown)))
  }
  id <- as.character(id)
  if (length(id) != 1 || !id %in% ids) {
    rlang::abort(c("`id` must be a single id present in the data.",
                   i = paste0("Available: ", shown)))
  }
  id
}
