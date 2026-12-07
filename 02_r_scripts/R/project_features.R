# project_features.R -----------------------------------------------------------
# Dimension reduction (project_features()) and its plot() method for the wide
# tibble calc_features() returns: one row per bout, feature columns named
# <family>__<stream>__<feature> (older outputs: <feature_set>__<stream>__<feature>).
#
# Adapted from theftdlc::project() and theftdlc:::plot.feature_projection().
# theftdlc's calculate_features() returns a LONG feature_calculations object
# (id, group, feature_set, names, values) with one measured variable, so
# project() first pivots it wide. calc_features() is already wide -- same
# principle as the tsibble itself: genuinely multivariate, no fold/unfold --
# so here we just select the feature columns and normalise each in place;
# there is no long-to-wide reshape at all.
#
# Requires: normaliseR, tibble, dplyr, rlang, stats, and, depending on
# low_dim_method: Rtsne (tSNE), MASS (KruskalMDS, SammonMDS), umap (UMAP).
# ggplot2 for plot.calc_projection().
#
# Deliberate deviations from theftdlc, needed so every low_dim_method produces
# the SAME shape and one simple plot() method can serve all of them:
#   * PCA: theftdlc's project() puts the raw prcomp object in BOTH ModelFit
#     and ProjectedData, and its plot() then re-derives 2D coordinates via
#     broom::augment()/tidy(). We extract the first two PC scores into
#     ProjectedData ($id/$.fitted1/$.fitted2) directly and keep the full
#     prcomp object only in ModelFit -- no broom dependency needed.
#   * KruskalMDS / SammonMDS: theftdlc's project() attaches the row id to
#     `fits$id` (the MODEL FIT, i.e. the isoMDS/sammon() return value) rather
#     than `projected$id` -- an apparent bug: ProjectedData for these two
#     methods ends up with no id column at all, and its own plot() method
#     (which reads $ProjectedData$.fitted1) would also fail on them, since
#     those columns are unnamed there too. Both are fixed here.
#
# Column selection: `feature_set` filters by set MEMBERSHIP, read from the
# "feature_info" attribute calc_features() attaches (a column can belong to
# several sets, e.g. ODBA is in collins, harvey_carroll, yu_full ...). So
# `feature_set = "collins"` gives exactly Collins' 10 features, and
# `feature_set = c("collins", "arrieta")` gives their union, no duplicates.
# For outputs without the attribute (older versions of calc_features(), or a
# tibble rebuilt from a CSV), the first part of the column name is used as
# the set, as before. NULL uses every feature column present. `cols` selects exact feature column
# names instead (e.g. for a UI that lets someone tick individual features, not
# whole sets); give one or the other, not both. `Data` in the returned object
# is always the untouched, full `data` you passed in regardless of which
# columns were modelled -- so plot()'s `colour_by` can reference ANY original
# column, feature or not, even one that wasn't part of this particular run.
#
# Hyperparameters: `params` takes each method's key settings (UMAP n_neighbors,
# min_dist, metric, n_epochs; tSNE perplexity, theta, ...; MDS distance metric
# and iterations; PCA centring and which components to plot). The table in
# .dr_param_spec() defines names, defaults, ranges and help text, and drives
# the explore_features() controls too; projection_params() prints it. Values
# are checked, data-dependent limits capped with a message (e.g. tSNE
# perplexity < (n - 1) / 3), and the values used are stored in $Params and
# shown in the plot subtitle. Anything else the underlying function accepts
# still goes through `...`.
#
# Change from earlier versions: PCA now centres features by default
# (params = list(center = FALSE) restores the old behaviour). Uncentred PCA
# makes PC1 track each bout's overall mean level instead of its main
# direction of variation, unless the normalisation already centres (zScore).

# Split calc_features() output into feature columns (matched by the
# <feature_set>__<stream>__<feature> naming, i.e. exactly two "__" delimiters)
# and everything else (key + context columns).
.split_feature_cols <- function(nms) {
    n_delim <- lengths(regmatches(nms, gregexpr("__", nms, fixed = TRUE)))
    is_feat <- n_delim == 2
    info <- NULL
    if (any(is_feat)) {
        parts <- strsplit(nms[is_feat], "__", fixed = TRUE)
        info <- tibble::tibble(
            column = nms[is_feat],
            feature_set = vapply(parts, `[`, character(1), 1),
            stream = vapply(parts, `[`, character(1), 2),
            feature = vapply(parts, `[`, character(1), 3)
        )
    }
    list(feature = nms[is_feat], meta = nms[!is_feat], info = info)
}

# Which feature set(s) each feature column belongs to: from the
# "feature_info" attribute when present, else the first part of the name.
.feature_membership <- function(data) {
    parts <- .split_feature_cols(names(data))
    info <- attr(data, "feature_info", exact = TRUE)
    if (!is.null(info) && all(c("column", "feature_set") %in% names(info))) {
        info <- info[info$column %in% parts$feature, c("column", "feature_set")]
        if (nrow(info)) return(unique(info))
    }
    if (is.null(parts$info)) {
        return(tibble::tibble(column = character(), feature_set = character()))
    }
    parts$info[c("column", "feature_set")]
}

# ---- per-method hyperparameters ------------------------------------------------
# One table drives both project_features(params = ...) and the explore_features()
# controls, so defaults, ranges and help text cannot drift apart. Defaults are
# each package's own defaults, except PCA's `center` (see below).
#   type   "int", "num", "choice" or "lgl"
#   widget "slider" or "numeric" (int/num only) -- how explore_features() shows it
#   min/max: allowed range (sliders use it as the track; values outside are refused)
.dr_param_spec <- function() {
    p <- function(name, type, default, label, help, min = NA, max = NA, step = NA,
                  choices = NULL, widget = "numeric") {
        list(name = name, type = type, default = default, label = label, help = help,
             min = min, max = max, step = step, choices = choices, widget = widget)
    }
    dist_choices <- c("euclidean", "manhattan", "maximum", "canberra")
    dist_help <- "Distance between bouts (stats::dist). Euclidean matches PCA; manhattan is less dominated by a few large feature differences."
    list(
        PCA = list(
            p("center", "lgl", TRUE, "Centre features",
              "Subtract each feature's mean first. PCA assumes centred data; without it PC1 mostly captures the overall mean level (matters for every normalisation except zScore, which is already centred)."),
            p("pc_x", "int", 1L, "Component on x", "Principal component plotted on the x axis.", 1, 20, 1),
            p("pc_y", "int", 2L, "Component on y", "Principal component plotted on the y axis.", 1, 20, 1)
        ),
        tSNE = list(
            p("perplexity", "num", 30, "Perplexity",
              "Roughly the number of neighbours each bout 'pays attention to'. Low (5-15): fine local clusters, may fragment behaviours; high (50+): smoother, more global layout. Must be < (n bouts - 1) / 3; capped automatically.",
              2, 100, 1, widget = "slider"),
            p("theta", "num", 0.5, "Theta (speed/accuracy)",
              "Barnes-Hut approximation. 0 = exact (slow for > ~2,000 bouts); 0.5 = default; higher = faster, coarser.",
              0, 1, 0.05, widget = "slider"),
            p("max_iter", "int", 1000L, "Iterations", "Optimisation iterations. Increase if the layout still looks like a ball or is changing between seeds.", 250, 10000, 250),
            p("exaggeration_factor", "num", 12, "Early exaggeration",
              "How strongly clusters are pulled apart in the first 250 iterations. Higher = more white space between clusters.", 1, 50, 1),
            p("pca", "lgl", TRUE, "Initial PCA", "Reduce to `initial_dims` principal components before t-SNE (faster, denoises)."),
            p("initial_dims", "int", 50L, "Initial PCA dimensions", "Number of PCs kept by the initial PCA (capped at the number of features).", 2, 500, 1)
        ),
        UMAP = list(
            p("n_neighbors", "int", 15L, "Number of neighbours",
              "THE key UMAP setting. Small (5-10): emphasises local structure, many small clusters; large (50-200): emphasises global structure, fewer, broader groups. Capped at n bouts - 1.",
              2, 200, 1, widget = "slider"),
            p("min_dist", "num", 0.1, "Minimum distance",
              "How tightly points may pack in the plot. Small (0-0.1): tight, well-separated clumps (good for seeing clusters); large (0.5+): even spread (good for seeing continua/gradients). Cosmetic for the layout, not the neighbour graph.",
              0, 0.99, 0.01, widget = "slider"),
            p("metric", "choice", "euclidean", "Distance metric",
              "How similarity between bouts is measured. 'cosine'/'pearson' compare the shape of the feature profile and ignore overall magnitude.",
              choices = c("euclidean", "manhattan", "cosine", "pearson")),
            p("n_epochs", "int", 200L, "Epochs", "Optimisation iterations. Increase (e.g. 500) for large datasets or if layouts differ a lot between seeds.", 50, 2000, 50)
        ),
        ClassicalMDS = list(
            p("dist_method", "choice", "euclidean", "Distance metric", dist_help, choices = dist_choices)
        ),
        KruskalMDS = list(
            p("dist_method", "choice", "euclidean", "Distance metric", dist_help, choices = dist_choices),
            p("maxit", "int", 50L, "Max iterations", "Iterations of the stress minimisation (MASS::isoMDS).", 10, 1000, 10)
        ),
        SammonMDS = list(
            p("dist_method", "choice", "euclidean", "Distance metric", dist_help, choices = dist_choices),
            p("niter", "int", 100L, "Max iterations", "Iterations of Sammon's stress minimisation (MASS::sammon).", 10, 1000, 10),
            p("magic", "num", 0.2, "Step size ('magic')", "Initial step size; lower it if the stress diverges.", 0.01, 1, 0.01)
        )
    )
}

#' Hyperparameters available for each projection method
#'
#' @param method NULL (all) or one of the `low_dim_method` names.
#' @return A tibble: method, param, default, range/choices and what it does.
#' @examples
#' projection_params("UMAP")
projection_params <- function(method = NULL) {
    spec <- .dr_param_spec()
    if (!is.null(method)) {
        bad <- setdiff(method, names(spec))
        if (length(bad)) rlang::abort(paste0("Unknown method(s): ", paste(bad, collapse = ", "),
                                             ". Choose from: ", paste(names(spec), collapse = ", ")))
        spec <- spec[method]
    }
    rows <- lapply(names(spec), function(m) lapply(spec[[m]], function(s) tibble::tibble(
        method = m, param = s$name, default = format(s$default),
        allowed = if (s$type == "choice") paste(s$choices, collapse = " | ")
                  else if (s$type == "lgl") "TRUE | FALSE"
                  else paste0(s$min, " to ", s$max),
        description = s$help
    )))
    dplyr::bind_rows(unlist(rows, recursive = FALSE))
}

# Merge user `params` over the defaults for `method`, check names, types and
# ranges, and cap data-dependent limits (with a message). Returns a named list.
.resolve_dr_params <- function(method, params, n, d, say) {
    spec <- .dr_param_spec()
    sp <- spec[[method]]
    names(sp) <- vapply(sp, `[[`, character(1), "name")
    params <- params %||% list()
    if (!is.list(params) || (length(params) && (is.null(names(params)) || any(names(params) == "")))) {
        rlang::abort("`params` must be a named list, e.g. params = list(n_neighbors = 30, min_dist = 0.05).")
    }
    unknown <- setdiff(names(params), names(sp))
    if (length(unknown)) {
        elsewhere <- vapply(unknown, function(u) {
            m <- names(spec)[vapply(spec, function(x) u %in% vapply(x, `[[`, character(1), "name"), logical(1))]
            if (length(m)) paste0(u, " (belongs to ", paste(m, collapse = "/"), ")") else u
        }, character(1))
        rlang::abort(c(
            paste0("`params` not used by ", method, ": ", paste(elsewhere, collapse = ", ")),
            i = paste0(method, " takes: ", if (length(sp)) paste(names(sp), collapse = ", ") else "nothing"),
            i = "See projection_params(). Other arguments of the underlying function can still go in `...`."
        ))
    }
    out <- lapply(sp, `[[`, "default")
    for (nm in names(params)) {
        s <- sp[[nm]]; v <- params[[nm]]
        if (length(v) != 1 || is.na(v)) rlang::abort(paste0("`params$", nm, "` must be a single value."))
        if (s$type %in% c("int", "num")) {
            if (!is.numeric(v)) rlang::abort(paste0("`params$", nm, "` must be a number."))
            if (v < s$min || v > s$max) {
                rlang::abort(paste0("`params$", nm, "` = ", v, " is outside ", s$min, " to ", s$max, "."))
            }
            if (s$type == "int") v <- as.integer(round(v))
        } else if (s$type == "choice") {
            if (!v %in% s$choices) rlang::abort(paste0("`params$", nm, "` must be one of: ", paste(s$choices, collapse = ", ")))
        } else if (!is.logical(v)) {
            rlang::abort(paste0("`params$", nm, "` must be TRUE or FALSE."))
        }
        out[[nm]] <- v
    }
    cap <- function(nm, limit, why) {
        if (!is.null(out[[nm]]) && out[[nm]] > limit) {
            # only tell the user when they chose the value themselves
            if (nm %in% names(params)) say(nm, " = ", out[[nm]], " reduced to ", limit, " (", why, ").")
            out[[nm]] <<- if (sp[[nm]]$type == "int") as.integer(limit) else limit
        }
    }
    if (method == "tSNE") {
        cap("perplexity", floor((n - 1) / 3 - 1e-9), paste0("t-SNE needs perplexity < (n bouts - 1) / 3 with ", n, " bouts"))
        cap("initial_dims", d, paste0("only ", d, " features"))
    }
    if (method == "UMAP") cap("n_neighbors", n - 1, paste0("only ", n, " bouts"))
    if (method == "PCA") {
        cap("pc_x", min(n, d), "number of components available")
        cap("pc_y", min(n, d), "number of components available")
        if (out$pc_x == out$pc_y) rlang::abort("`params$pc_x` and `params$pc_y` must differ.")
    }
    out
}

# "n_neighbors = 15, min_dist = 0.1" for subtitles and summaries.
.format_dr_params <- function(p) {
    if (!length(p)) return("")
    paste(paste0(names(p), " = ", vapply(p, function(v) format(v), character(1))), collapse = ", ")
}


#' Reduce a calc_features() feature tibble to two dimensions
#'
#' @param data           Output of calc_features(): one row per bout/sample,
#'                       feature columns named <feature_set>__<stream>__<feature>.
#' @param feature_set    Character vector of feature_set(s) to project (e.g.
#'                       "catch22", or c("catch22", "rabc_time2")). NULL
#'                       (default) uses every feature column present. Give
#'                       this or `cols`, not both.
#' @param cols           Character vector of EXACT feature column names to
#'                       project (e.g. for per-feature, not per-set, selection).
#'                       Give this or `feature_set`, not both.
#' @param norm_method    One of "zScore", "Sigmoid", "RobustSigmoid", "MinMax",
#'                       "MaxAbs" (normaliseR::normalise()), applied per feature,
#'                       across bouts.
#' @param unit_int       Also rescale into the unit interval [0, 1] afterwards.
#' @param low_dim_method One of "PCA", "tSNE", "ClassicalMDS", "KruskalMDS",
#'                       "SammonMDS", "UMAP".
#' @param params         Named list of hyperparameters for `low_dim_method`,
#'                       e.g. list(n_neighbors = 30, min_dist = 0.05) for UMAP
#'                       or list(perplexity = 50) for tSNE. Unset ones keep
#'                       their defaults. projection_params() lists them all.
#' @param na_removal     "feature" (default): drop any feature column with an
#'                       NA, keeping every bout. "sample": keep every feature
#'                       column, drop any bout with an NA.
#' @param seed           Integer for set.seed(), used by the stochastic methods
#'                       (tSNE, UMAP).
#' @param verbose        Print progress / NA-removal messages.
#' @param ...            Passed on to the underlying method: stats::prcomp(),
#'                       Rtsne::Rtsne(), stats::cmdscale(), MASS::isoMDS(),
#'                       MASS::sammon(), or umap::umap().
#'
#' @return An object of class "calc_projection", a list with:
#'   Data           the `data` you passed in, unmodified
#'   Meta           the non-feature (key/context) columns that survived NA
#'                  removal, plus `..row_id..` (matches ProjectedData$id)
#'   ModelData      the normalised, NA-handled feature matrix actually modelled
#'   ProjectedData  tibble(id, .fitted1, .fitted2), one row per surviving bout
#'   ModelFit       the raw fit object (prcomp / Rtsne / cmdscale / isoMDS /
#'                  sammon / umap)
#'   LowDimMethod   the `low_dim_method` used
#'   Params         the hyperparameters actually used (after defaults/capping)
#'   Seed           the seed used
#' @examples
#' calc_features(vultures_tsbl, c(acc_x, acc_y, acc_z), feature_set = "catch22") |>
#'   project_features(norm_method = "RobustSigmoid", unit_int = TRUE,
#'                    low_dim_method = "PCA") |>
#'   plot()
#' # UMAP emphasising global structure, with tighter clumps
#' project_features(feats, norm_method = "RobustSigmoid", low_dim_method = "UMAP",
#'                  params = list(n_neighbors = 50, min_dist = 0.02))
project_features <- function(
    data,
    feature_set = NULL,
    cols = NULL,
    norm_method = c("zScore", "Sigmoid", "RobustSigmoid", "MinMax", "MaxAbs"),
    unit_int = FALSE,
    low_dim_method = c(
        "PCA",
        "tSNE",
        "ClassicalMDS",
        "KruskalMDS",
        "SammonMDS",
        "UMAP"
    ),
    params = list(),
    na_removal = c("feature", "sample"),
    seed = 123,
    verbose = TRUE,
    ...
) {
    say <- function(...) if (verbose) rlang::inform(paste0(...))

    if (!is.data.frame(data)) {
        rlang::abort(
            "`data` must be a tibble/data.frame -- the output of calc_features()."
        )
    }
    norm_method <- match.arg(norm_method)
    low_dim_method <- match.arg(low_dim_method)
    na_removal <- match.arg(na_removal)

    # ---- which columns are features, and which feature_set(s) do they belong to --
    parts <- .split_feature_cols(names(data))
    if (length(parts$feature) == 0) {
        rlang::abort(
            "No `<family>__<stream>__<feature>` columns found. Is `data` the output of calc_features()?"
        )
    }
    if (!is.null(feature_set) && !is.null(cols)) {
        rlang::abort("Give either `feature_set` or `cols`, not both.")
    }
    if (!is.null(cols)) {
        unknown <- setdiff(cols, parts$feature)
        if (length(unknown)) {
            rlang::abort(c(
                paste0(
                    "`cols` not found among feature columns: ",
                    paste(unknown, collapse = ", ")
                ),
                i = "Feature columns are named <family>__<stream>__<feature>."
            ))
        }
        parts$info <- parts$info[parts$info$column %in% cols, ]
        parts$feature <- cols
    } else if (!is.null(feature_set)) {
        member <- .feature_membership(data)
        available <- unique(member$feature_set)
        unknown <- setdiff(feature_set, available)
        if (length(unknown)) {
            rlang::abort(c(
                paste0(
                    "`feature_set` not present in `data`: ",
                    paste(unknown, collapse = ", ")
                ),
                i = paste0("Available: ", paste(available, collapse = ", "))
            ))
        }
        keep_cols <- unique(member$column[member$feature_set %in% feature_set])
        parts$feature <- parts$feature[parts$feature %in% keep_cols] # original column order
        parts$info <- parts$info[parts$info$column %in% parts$feature, ]
    }
    if (length(parts$feature) < 2) {
        rlang::abort(
            "Need at least 2 feature columns to project to 2 dimensions."
        )
    }

    # ---- normalise every selected feature column in place; no reshape needed -----
    meta <- tibble::as_tibble(data[parts$meta])
    meta$..row_id.. <- as.character(seq_len(nrow(data)))

    wide <- as.data.frame(data[parts$feature])
    wide[] <- lapply(wide, function(v) {
        normaliseR::normalise(
            as.numeric(v),
            norm_method = norm_method,
            unit_int = unit_int
        )
    })
    rownames(wide) <- meta$..row_id..

    n_features <- ncol(wide)
    n_samples <- nrow(wide)

    if (na_removal == "feature") {
        keep_col <- vapply(wide, function(v) !anyNA(v), logical(1))
        wide <- wide[, keep_col, drop = FALSE]
    } else {
        keep_row <- stats::complete.cases(wide)
        wide <- wide[keep_row, , drop = FALSE]
        meta <- meta[keep_row, , drop = FALSE]
    }

    n_features_omitted <- n_features - ncol(wide)
    n_samples_omitted <- n_samples - nrow(wide)
    if (n_features_omitted > 0) {
        say(n_features_omitted, " feature(s) omitted due to NAs.")
    }
    if (n_samples_omitted > 0) {
        say(n_samples_omitted, " bout(s) omitted due to NAs.")
    }
    if (ncol(wide) < 2) {
        rlang::abort(
            "Fewer than 2 features survive NA removal; try `na_removal = \"sample\"`, or a different `feature_set`."
        )
    }
    if (nrow(wide) < 3) {
        rlang::abort("Fewer than 3 bouts survive NA removal.")
    }

    # ---- hyperparameters ------------------------------------------------------------
    hp <- .resolve_dr_params(low_dim_method, params, n = nrow(wide), d = ncol(wide), say = say)
    dots <- names(list(...))
    clash <- intersect(dots, c(names(hp), "dist_method"))
    if (length(clash)) {
        rlang::abort(paste0("Give ", paste(clash, collapse = ", "), " in `params`, not in `...`."))
    }

    # ---- dimension reduction -------------------------------------------------------
    set.seed(seed)
    ids <- rownames(wide)
    dist_wide <- function() stats::dist(wide, method = hp$dist_method)

    if (low_dim_method == "PCA") {
        fit <- stats::prcomp(wide, center = hp$center, scale. = FALSE, ...)
        projected <- tibble::tibble(
            id = ids,
            .fitted1 = fit$x[, hp$pc_x],
            .fitted2 = fit$x[, hp$pc_y]
        )
    } else if (low_dim_method == "tSNE") {
        fit <- Rtsne::Rtsne(
            as.matrix(wide),
            dims = 2,
            perplexity = hp$perplexity,
            theta = hp$theta,
            max_iter = hp$max_iter,
            exaggeration_factor = hp$exaggeration_factor,
            pca = hp$pca,
            initial_dims = hp$initial_dims,
            check_duplicates = FALSE,
            ...
        )
        projected <- tibble::tibble(
            id = ids,
            .fitted1 = fit$Y[, 1],
            .fitted2 = fit$Y[, 2]
        )
    } else if (low_dim_method == "ClassicalMDS") {
        fit <- stats::cmdscale(dist_wide(), k = 2, ...)
        projected <- tibble::tibble(
            id = ids,
            .fitted1 = fit[, 1],
            .fitted2 = fit[, 2]
        )
    } else if (low_dim_method == "KruskalMDS") {
        fit <- MASS::isoMDS(dist_wide(), k = 2, maxit = hp$maxit, trace = FALSE, ...)
        projected <- tibble::tibble(
            id = ids,
            .fitted1 = fit$points[, 1],
            .fitted2 = fit$points[, 2]
        )
    } else if (low_dim_method == "SammonMDS") {
        fit <- MASS::sammon(dist_wide(), k = 2, niter = hp$niter, magic = hp$magic, trace = FALSE, ...)
        projected <- tibble::tibble(
            id = ids,
            .fitted1 = fit$points[, 1],
            .fitted2 = fit$points[, 2]
        )
    } else {
        fit <- umap::umap(
            as.matrix(wide),
            n_components = 2,
            n_neighbors = hp$n_neighbors,
            min_dist = hp$min_dist,
            metric = hp$metric,
            n_epochs = hp$n_epochs,
            random_state = seed,
            ...
        )
        projected <- tibble::tibble(
            id = ids,
            .fitted1 = fit$layout[, 1],
            .fitted2 = fit$layout[, 2]
        )
    }

    structure(
        list(
            Data = data,
            Meta = meta,
            ModelData = wide,
            ProjectedData = projected,
            ModelFit = fit,
            LowDimMethod = low_dim_method,
            Params = hp,
            Seed = seed
        ),
        class = "calc_projection"
    )
}

#' Plot a calc_projection object
#'
#' @param x            A "calc_projection" object from project_features().
#' @param colour_by    Name of a column to colour points by: a column from
#'                     `x$Meta` (context, e.g. "label", "id" -- discrete
#'                     palette), OR the name of any column in `x$Data` (e.g. a
#'                     feature, whether or not it was used in this particular
#'                     projection -- continuous gradient). Defaults to "label"
#'                     if present, else no colour.
#' @param show_covariance Draw a covariance ellipse per colour group. Ignored
#'                     if `colour_by` is NULL or continuous (a feature value).
#' @param ...          Unused; present for S3 consistency.
#' @return A ggplot object.
#' @export
plot.calc_projection <- function(
    x,
    colour_by = NULL,
    show_covariance = TRUE,
    ...
) {
    if (!inherits(x, "calc_projection")) {
        rlang::abort(
            "`x` must be a calc_projection object (see project_features())."
        )
    }

    fits <- x$ProjectedData
    meta_cols <- setdiff(names(x$Meta), "..row_id..")

    if (is.null(colour_by) && "label" %in% meta_cols) {
        colour_by <- "label"
    }

    is_continuous <- FALSE
    if (!is.null(colour_by)) {
        if (colour_by %in% meta_cols) {
            grp <- stats::setNames(
                x$Meta[c("..row_id..", colour_by)],
                c("id", "group_id")
            )
            fits <- dplyr::inner_join(fits, grp, by = "id")
            fits$group_id <- factor(fits$group_id)
        } else if (colour_by %in% names(x$Data)) {
            row_idx <- as.integer(x$Meta$..row_id..)
            val <- x$Data[[colour_by]][row_idx]
            fits$group_id <- val[match(fits$id, x$Meta$..row_id..)]
            is_continuous <- is.numeric(fits$group_id)
            if (!is_continuous) fits$group_id <- factor(fits$group_id)
        } else {
            rlang::abort(c(
                paste0("`colour_by` not found: ", colour_by),
                i = paste0(
                    "Context columns: ",
                    paste(meta_cols, collapse = ", ")
                ),
                i = "Or any column name from the original data passed to project_features() (e.g. a feature, for a continuous gradient)."
            ))
        }
    }

    if (x$LowDimMethod == "PCA") {
        pct <- round(100 * x$ModelFit$sdev^2 / sum(x$ModelFit$sdev^2))
        pcs <- c(x$Params$pc_x %||% 1L, x$Params$pc_y %||% 2L)
        xlab <- paste0("PC", pcs[1], " (", pct[pcs[1]], "%)")
        ylab <- paste0("PC", pcs[2], " (", pct[pcs[2]], "%)")
    } else {
        xlab <- "Dimension 1"
        ylab <- "Dimension 2"
    }

    pt_size <- if (nrow(fits) > 200) 1.5 else 2.25
    p <- ggplot2::ggplot(
        fits,
        ggplot2::aes(x = .data$.fitted1, y = .data$.fitted2)
    )

    if (!is.null(colour_by) && is_continuous) {
        p <- p +
            ggplot2::geom_point(
                ggplot2::aes(colour = .data$group_id),
                size = pt_size
            ) +
            ggplot2::scale_colour_viridis_c() +
            ggplot2::labs(colour = colour_by)
    } else if (!is.null(colour_by)) {
        n_levels <- nlevels(fits$group_id)
        use_viridis <- n_levels > 8 # RColorBrewer's Dark2 supports at most 8 distinct colours;
        # beyond that it silently assigns NA, and ggplot2 then drops
        # those points entirely -- viridis scales to any n instead.
        if (isTRUE(show_covariance)) {
            p <- p +
                ggplot2::stat_ellipse(
                    ggplot2::aes(fill = .data$group_id),
                    geom = "polygon",
                    alpha = 0.2
                ) +
                ggplot2::guides(fill = "none") +
                (if (use_viridis) {
                    ggplot2::scale_fill_viridis_d()
                } else {
                    ggplot2::scale_fill_brewer(palette = "Dark2")
                })
        }
        p <- p +
            ggplot2::geom_point(
                ggplot2::aes(colour = .data$group_id),
                size = pt_size
            ) +
            (if (use_viridis) {
                ggplot2::scale_colour_viridis_d()
            } else {
                ggplot2::scale_colour_brewer(palette = "Dark2")
            }) +
            ggplot2::labs(colour = colour_by)
    } else {
        p <- p + ggplot2::geom_point(size = pt_size, colour = "black")
    }

    p +
        ggplot2::labs(
            title = "Low-dimensional projection of bouts",
            subtitle = paste0(
                "Dimension reduction: ", x$LowDimMethod,
                if (length(x$Params)) paste0(" (", .format_dr_params(x$Params), ")") else ""
            ),
            x = xlab,
            y = ylab
        ) +
        ggplot2::theme_bw() +
        ggplot2::theme(
            panel.grid.minor = ggplot2::element_blank(),
            legend.position = "bottom"
        )
}
