# explore_features.R -----------------------------------------------------------
# Interactive Shiny app wrapping project_features() / plot.calc_projection(),
# inspired by rabc::plot_UMAP() but adapted to calc_features()'s single wide
# tibble and project_features()'s full range of low_dim_method options.
#
# Requires: shiny, bslib, plus everything project_features.R requires. Source
# project_features.R (and calculate_features.R, which it needs) first.
#
# Structure (one page, not rabc's three tabs -- merged into one control panel):
#   Sidebar -- feature sets (checkboxes, populated from the feature_set
#     prefixes actually present in `data`'s column names), an optional
#     fine-tune multi-select for individual features (grouped by set), then
#     normalisation / NA-handling / low_dim_method controls, and a "Project"
#     button. Colour-by and the covariance-ellipse toggle sit below the
#     button: they restyle the CURRENT projection instantly (cheap), while
#     everything above the button requires a fresh Project click, since
#     re-running tSNE/UMAP on every checkbox tick would be slow and annoying.
#   Main panel -- the plot, reusing plot.calc_projection() as-is (no
#     duplicated plotting code), plus a small summary of the current
#     settings and any NA-removal messages from project_features().
#
# "Colour by" lists BOTH context columns (id, label, attachment, segment, ...
#   -- discrete palette) and every feature column in the FULL original
#   dataset (continuous gradient), not just whichever ones are currently
#   toggled on for the projection -- project_features() always keeps `Data`
#   as the untouched original tibble for exactly this: seeing how a feature
#   maps onto a projection built from a DIFFERENT set of features.
#
# Hyperparameters: under "Method", a panel of controls for the chosen method
# only (sliders for the settings that matter most, number boxes for
# iterations, drop-downs for metrics), built from the same table as
# project_features(params = ...) (.dr_param_spec()), so ranges and defaults
# always match. Hover the (?) after a label for what it does. A seed box sits
# alongside: tSNE and UMAP layouts change with the seed, so try 2-3 seeds
# before trusting a structure. "Reset" restores the method's defaults. Like
# everything above the button, changes take effect on the next Project click.

#' Launch the feature projection explorer
#'
#' @param data Output of calc_features(): one row per bout, feature columns
#'   named <family>__<stream>__<feature>. Feature-set checkboxes come from
#'   its "feature_info" attribute (a feature can be in several sets).
#' @return A shiny.appobj (call the function to launch it).
#' @examples
#' calc_features(vultures_tsbl, c(acc_x, acc_y, acc_z),
#'              feature_set = c("catch22", "rabc_time2")) |>
#'   explore_features()
explore_features <- function(data) {
    if (
        !exists("project_features", mode = "function") ||
            !exists(".split_feature_cols", mode = "function")
    ) {
        rlang::abort(
            "Source project_features.R first (this builds on project_features() and plot.calc_projection())."
        )
    }
    if (!is.data.frame(data)) {
        rlang::abort(
            "`data` must be a tibble/data.frame -- the output of calc_features()."
        )
    }

    parts <- .split_feature_cols(names(data))
    if (length(parts$feature) == 0) {
        rlang::abort(
            "No `<family>__<stream>__<feature>` columns found. Is `data` the output of calc_features()?"
        )
    }

    member <- .feature_membership(data) # column x feature_set (from feature_info)
    feature_sets <- unique(member$feature_set)
    meta_cols <- parts$meta
    # fine-tune list grouped by family (first part of the name): a feature shared
    # by several sets appears once
    families <- unique(parts$info$feature_set)
    by_family <- split(
        parts$info$column,
        factor(parts$info$feature_set, levels = families)
    )
    colour_choices <- list(Context = meta_cols, Features = sort(parts$feature))
    default_colour <- if ("label" %in% meta_cols) "label" else meta_cols[1]

    # one conditionalPanel of hyperparameter controls per method
    hp_spec <- .dr_param_spec()
    hp_id <- function(m, nm) paste0("hp_", m, "_", nm)
    hp_label <- function(s) {
        shiny::tags$span(s$label, " ", shiny::tags$span("(?)", title = s$help,
                         style = "cursor:help;color:#6c757d;font-size:0.85em"))
    }
    hp_input <- function(m, s) {
        id <- hp_id(m, s$name)
        switch(
            s$type,
            lgl = shiny::checkboxInput(id, hp_label(s), value = s$default),
            choice = shiny::selectInput(id, hp_label(s), choices = s$choices, selected = s$default),
            if (s$widget == "slider") {
                shiny::sliderInput(id, hp_label(s), min = s$min, max = s$max, value = s$default, step = s$step)
            } else {
                shiny::numericInput(id, hp_label(s), value = s$default, min = s$min, max = s$max, step = s$step)
            }
        )
    }
    hp_panels <- lapply(names(hp_spec), function(m) {
        shiny::conditionalPanel(
            sprintf("input.low_dim_method == '%s'", m),
            shiny::tags$div(
                style = "border-left:3px solid #dee2e6;padding-left:8px;margin-bottom:8px",
                shiny::tags$small(shiny::strong(paste0(m, " settings"))),
                lapply(hp_spec[[m]], function(s) hp_input(m, s))
            )
        )
    })

    ui <- bslib::page_sidebar(
        title = "Feature projection explorer",
        sidebar = bslib::sidebar(
            width = 340,
            shiny::checkboxGroupInput(
                "feature_sets",
                "Feature sets",
                choices = feature_sets,
                selected = feature_sets
            ),
            shiny::checkboxInput(
                "fine_tune",
                "Fine-tune individual features",
                value = FALSE
            ),
            shiny::conditionalPanel(
                "input.fine_tune",
                shiny::selectizeInput(
                    "features_custom",
                    NULL,
                    choices = by_family,
                    multiple = TRUE,
                    options = list(
                        placeholder = "Defaults to all features in the checked sets above"
                    )
                )
            ),
            shiny::hr(),
            shiny::selectInput(
                "norm_method",
                "Normalisation",
                choices = c(
                    "zScore",
                    "Sigmoid",
                    "RobustSigmoid",
                    "MinMax",
                    "MaxAbs"
                )
            ),
            shiny::checkboxInput(
                "unit_int",
                "Rescale to [0, 1] afterwards",
                value = FALSE
            ),
            shiny::selectInput(
                "na_removal",
                "NA handling",
                choices = c(
                    "Drop features with any NA" = "feature",
                    "Drop bouts with any NA" = "sample"
                )
            ),
            shiny::selectInput(
                "low_dim_method",
                "Method",
                choices = c(
                    "PCA",
                    "tSNE",
                    "ClassicalMDS",
                    "KruskalMDS",
                    "SammonMDS",
                    "UMAP"
                )
            ),
            hp_panels,
            shiny::numericInput("seed", "Seed (tSNE / UMAP)", value = 123, min = 1, step = 1),
            shiny::actionButton("hp_reset", "Reset method settings", class = "btn-sm btn-outline-secondary"),
            shiny::hr(),
            shiny::actionButton("go", "Project", class = "btn-primary"),
            shiny::hr(),
            shiny::selectInput(
                "colour_by",
                "Colour by",
                choices = colour_choices,
                selected = default_colour
            ),
            shiny::checkboxInput(
                "show_covariance",
                "Show covariance ellipse",
                value = TRUE
            )
        ),
        shiny::uiOutput("summary"),
        shiny::plotOutput("proj_plot", height = "600px")
    )

    server <- function(input, output, session) {
        chosen_cols <- shiny::reactive({
            if (isTRUE(input$fine_tune) && length(input$features_custom) > 0) {
                input$features_custom
            } else {
                unique(member$column[
                    member$feature_set %in% input$feature_sets
                ])
            }
        })

        shiny::observeEvent(input$hp_reset, {
            m <- input$low_dim_method
            for (s in hp_spec[[m]]) {
                id <- hp_id(m, s$name)
                switch(
                    s$type,
                    lgl = shiny::updateCheckboxInput(session, id, value = s$default),
                    choice = shiny::updateSelectInput(session, id, selected = s$default),
                    if (s$widget == "slider") shiny::updateSliderInput(session, id, value = s$default)
                    else shiny::updateNumericInput(session, id, value = s$default)
                )
            }
        })

        current_params <- function(m) {
            out <- lapply(hp_spec[[m]], function(s) input[[hp_id(m, s$name)]])
            names(out) <- vapply(hp_spec[[m]], `[[`, character(1), "name")
            out[!vapply(out, function(v) is.null(v) || (length(v) == 1 && is.na(v)), logical(1))]
        }

        projection <- shiny::eventReactive(input$go, {
            cols <- chosen_cols()
            shiny::validate(shiny::need(
                length(cols) >= 2,
                "Select at least 2 features to project."
            ))

            msgs <- character()
            proj <- tryCatch(
                withCallingHandlers(
                    project_features(
                        data,
                        cols = cols,
                        norm_method = input$norm_method,
                        unit_int = input$unit_int,
                        low_dim_method = input$low_dim_method,
                        params = current_params(input$low_dim_method),
                        na_removal = input$na_removal,
                        seed = if (is.na(input$seed)) 123 else input$seed,
                        verbose = TRUE
                    ),
                    message = function(m) {
                        msgs <<- c(msgs, trimws(conditionMessage(m)))
                        invokeRestart("muffleMessage")
                    }
                ),
                error = function(e) {
                    shiny::validate(shiny::need(FALSE, conditionMessage(e)))
                }
            )
            list(proj = proj, messages = msgs)
        })

        output$proj_plot <- shiny::renderPlot(
            {
                shiny::req(projection())
                plot(
                    projection()$proj,
                    colour_by = input$colour_by,
                    show_covariance = input$show_covariance
                )
            },
            height = function() session$clientData$output_proj_plot_width * 0.75
        )

        output$summary <- shiny::renderUI({
            shiny::req(projection())
            p <- projection()$proj
            shiny::tagList(
                shiny::p(
                    shiny::strong(paste0(
                        nrow(p$ModelData),
                        " bouts \u00d7 ",
                        ncol(p$ModelData),
                        " features"
                    )),
                    " -- ",
                    p$LowDimMethod,
                    ", ",
                    input$norm_method,
                    if (isTRUE(input$unit_int)) " (rescaled to [0, 1])" else "",
                    if (length(p$Params)) shiny::tags$br(),
                    if (length(p$Params)) shiny::tags$small(paste0(
                        .format_dr_params(p$Params),
                        if (p$LowDimMethod %in% c("tSNE", "UMAP")) paste0("; seed = ", p$Seed) else ""
                    ))
                ),
                if (length(projection()$messages)) {
                    shiny::tags$ul(lapply(
                        projection()$messages,
                        shiny::tags$li
                    ))
                }
            )
        })
    }

    shiny::shinyApp(ui, server)
}
