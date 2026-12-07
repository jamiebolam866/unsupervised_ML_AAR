# utils_project.R ----------------------------------------------------------------
# Project plumbing: where outputs go, and reading/saving tidy data.

#' Output folder for one script, created if missing
#'
#' @param type   "plots" (03_plots/), "reports" (04_reports/) or "tidy" (01_tidy_data/)
#' @param script The script's name, e.g. "06_screen"; NULL for the top folder
#' @param ...    Further sub-folders, e.g. the dataset name
#' @return The folder path.
out_dir <- function(type = c("plots", "reports", "tidy"), script = NULL, ...) {
  type <- match.arg(type)
  top <- c(plots = "03_plots", reports = "04_reports", tidy = "01_tidy_data")[[type]]
  d <- do.call(here::here, as.list(c(top, script, ...)))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

#' Save / read an object in 01_tidy_data/ by name (e.g. "vultures_tsbl")
#'
#' .rds keeps tsibble structure and the feature_info attribute, which CSV
#' would lose.
save_tidy <- function(x, name) {
  f <- file.path(out_dir("tidy"), paste0(name, ".rds"))
  saveRDS(x, f)
  rlang::inform(paste0("Saved ", name, " -> 01_tidy_data/", basename(f)))
  invisible(f)
}
read_tidy <- function(name) {
  f <- file.path(here::here("01_tidy_data"), paste0(name, ".rds"))
  if (!file.exists(f)) {
    rlang::abort(c(paste0("No 01_tidy_data/", name, ".rds yet."),
                   i = "Run the script that makes it first (see README.md)."))
  }
  readRDS(f)
}

#' Bouts per individual (top) and the share of each label (bottom)
#'
#' One row per bout from a tidy tsibble; individuals ordered by bout count.
plot_bout_counts <- function(tsbl, id_col = "id", bout_col = "bout", label_col = "label") {
  bouts <- tibble::as_tibble(tsbl) |>
    dplyr::distinct(dplyr::across(dplyr::any_of(c(id_col, bout_col, label_col))))
  ord <- bouts |> dplyr::count(.data[[id_col]], sort = TRUE) |> dplyr::pull(1)
  p_n <- bouts |>
    dplyr::count(.data[[id_col]], name = "n_bouts") |>
    ggplot2::ggplot(ggplot2::aes(factor(.data[[id_col]], ord), .data$n_bouts)) +
    ggplot2::geom_col(fill = "grey40") +
    ggplot2::labs(x = NULL, y = "Bouts") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90))
  if (!label_col %in% names(bouts)) return(p_n)
  p_prop <- bouts |>
    dplyr::count(.data[[id_col]], .data[[label_col]]) |>
    ggplot2::ggplot(ggplot2::aes(factor(.data[[id_col]], ord), .data$n, fill = .data[[label_col]])) +
    ggplot2::geom_col(position = "fill") +
    ggplot2::scale_y_continuous(labels = scales::percent) +
    ggplot2::scale_fill_brewer(palette = "Dark2") +
    ggplot2::labs(x = "ID", y = "Share of bouts", fill = "Behaviour") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90))
  p_n / p_prop + patchwork::plot_layout(heights = c(1, 2), guides = "collect")
}
