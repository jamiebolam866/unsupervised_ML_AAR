# 05_projection.R — 2-D projections of the features (PCA, UMAP, tSNE, MDS)
#
# In:  01_tidy_data/features_<dataset>.rds (04_features.R)
# Out: nothing saved by default: this is exploration. Save a plot with
#      ggsave(file.path(plot_dir, "<name>.png"), p, width = 8, height = 7).
#
# project_features(): normalise -> reduce to 2-D -> plot(colour_by = ...).
# Method settings go in `params`; projection_params() lists them all.
# explore_features(): the same in a Shiny app, with feature-set checkboxes
# and controls for each method's settings.

source(here::here("02_r_scripts/00_setup.R"))
script <- "05_projection"
plot_dir <- out_dir("plots", script)

vulture_features <- read_tidy("features_vultures")
cats_lab_features <- read_tidy("features_cats")
cats_unlab_features <- read_tidy("features_cats_unlab")

projection_params("UMAP") # settings, defaults, allowed ranges and what each does

# ── vultures ─────────────────────────────────────────────────────────────────
vulture_features |> project_features(feature_set = "collins") |> plot()

project_features(
  vulture_features,
  norm_method = "RobustSigmoid",
  low_dim_method = "UMAP",
  params = list(n_neighbors = 50, min_dist = 0.02)
) |>
  plot(colour_by = "label")

vulture_features |>
  project_features(norm_method = "zScore", unit_int = TRUE, low_dim_method = "UMAP", seed = 12) |>
  plot()

for (m in c("UMAP", "PCA", "tSNE")) {
  vulture_features |>
    project_features(norm_method = "zScore", feature_set = "rabc_time2", unit_int = TRUE,
                     low_dim_method = m, seed = 12) |>
    plot() |>
    print()
}

# object to inspect
v_proj <- vulture_features |>
  project_features(norm_method = "zScore", feature_set = "rabc_time2", unit_int = TRUE,
                   low_dim_method = "PCA", seed = 12)

# one behaviour against the rest, e.g. flapping
vulture_features |>
  mutate(label = if_else(label == "Flapping", "Flapping", "Other")) |>
  project_features(norm_method = "zScore", feature_set = "rabc_time2", unit_int = TRUE,
                   low_dim_method = "UMAP", seed = 12) |>
  plot()

# ── cats ─────────────────────────────────────────────────────────────────────
cats_lab_features |>
  project_features(norm_method = "zScore", feature_set = c("catch22", "rabc_time2", "rabc_freq"),
                   unit_int = TRUE, low_dim_method = "UMAP", seed = 12) |>
  plot()
cats_lab_features |>
  project_features(norm_method = "zScore", feature_set = "rabc_freq", unit_int = TRUE,
                   low_dim_method = "UMAP", seed = 12) |>
  plot()

# unlabelled: can we see patterns without labels?
for (fs_name in c("rabc_freq", "rabc_time2", "catch22")) {
  cats_unlab_features |>
    project_features(norm_method = "zScore", feature_set = fs_name, unit_int = TRUE,
                     low_dim_method = "UMAP", seed = 12) |>
    plot() |>
    print()
}

# ── quail ODBA ───────────────────────────────────────────────────────────────
quail_30 <- read_tidy("features_quail_odba_30min")
quail_30 |>
  project_features(norm_method = "RobustSigmoid", low_dim_method = "UMAP", params = list(n_neighbors = 15)) |>
  plot(colour_by = "id")

# ── interactive explorer ─────────────────────────────────────────────────────
vulture_features |> explore_features()
cats_lab_features |> explore_features()
cats_unlab_features |> explore_features()
quail_30 |> explore_features()
