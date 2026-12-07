# 06_screen.R — screen features before feature selection (screen_features())
#
# In:  01_tidy_data/features_<dataset>.rds (04_features.R)
#      01_tidy_data/vultures_tsbl.rds (01_import_vultures.R), for plot_signal()
# Out: 01_tidy_data/screen_<dataset>_<norm>.rds   the feature_screen objects
#      03_plots/06_screen/<dataset>_<norm>/        summary/groups/stability/pairs
#                                                  CSVs + the four plots
#
# screen_features() scores every feature on complementary criteria, with or
# without labels: redundancy, multimodality, Laplacian score, sparse k-means
# weights, stability across individuals, and (labelled data) separability.
# Also every label-free rule for K, incl. the gap statistic, which alone can
# say K = 1 (one behaviour / no structure): scr$k_rules, plot(scr, "k").
# Default normalisation: RobustSigmoid. ~5 min for the vultures (all sets).

source(here::here("02_r_scripts/00_setup.R"))
script <- "06_screen"

# tables + plots of one screen into 03_plots/06_screen/<name>/
save_screen <- function(scr, name, k = NULL) {
  d <- out_dir("plots", script, name)
  write_csv(scr$summary, file.path(d, "summary.csv"))
  write_csv(scr$groups, file.path(d, "groups.csv"))
  if (!is.null(scr$stability)) {
    write_csv(scr$stability, file.path(d, "stability.csv"))
  }
  if (!is.null(scr$pairs)) {
    write_csv(scr$pairs, file.path(d, "pairs.csv"))
  }
  if (!is.null(scr$stability)) {
    ggsave(
      file.path(d, "stability.png"),
      plot(scr, "stability"),
      width = 8,
      height = 5
    )
  }
  if (!is.null(scr$pairs)) {
    ggsave(
      file.path(d, "pairs.png"),
      plot(scr, "pairs"),
      width = 10,
      height = 7
    )
  }
  if (!is.null(scr$k_choice)) {
    # every label-free K rule, incl. the gap statistic (the K = 1 test)
    write_csv(scr$k_choice, file.path(d, "k_choice.csv"))
    ggsave(
      file.path(d, "k_rules.png"),
      plot(scr, "k"),
      width = 7,
      height = 10
    )
  }
  ggsave(
    file.path(d, "redundancy.png"),
    plot(scr, "redundancy"),
    width = 8,
    height = 7
  )
  if (!is.null(scr$clusters)) {
    k <- k %||% max(scr$stability$k[scr$stability$near_max %in% TRUE])
    ggsave(
      file.path(d, paste0("clusters_k", k, ".png")),
      plot(scr, "clusters", k = k),
      width = 8,
      height = 7
    )
  }
  save_tidy(scr, paste0("screen_", name))
}

vulture_features <- read_tidy("features_vultures")
vultures_tsbl <- read_tidy("vultures_tsbl")

# ── 1. vultures, RobustSigmoid (default) ─────────────────────────────────────
tic()
scr_vf <- screen_features(vulture_features) # default K sweep 2-12
toc() # ~275 s
save_screen(scr_vf, "vultures_robustsigmoid", k = 5)

scr_vf # summary, incl. the largest stable K
scr_vf$summary # one row per feature, all criteria
plot(scr_vf, "stability")
plot(scr_vf, "pairs")
plot(scr_vf, "redundancy")
for (k in c(2, 3, 5, 6)) {
  print(plot(scr_vf, "clusters", k = k))
}
scr_vf$scores
scr_vf$pairs
scr_vf$groups
scr_vf$stability

# Yu et al.'s reduced set only, z-score normalised
scr_vf_red <- screen_features(
  vulture_features,
  feature_set = "yu_reduced",
  norm_method = "zScore"
)

# ── 2. look at the clusters in the raw signals ───────────────────────────────
vult_cl <- add_clusters(vultures_tsbl, scr_vf, k = 5)

plot_signal(
  vult_cl,
  c(acc_x, acc_y, acc_z),
  mode = "individuals",
  behaviour = "Standing",
  shade_by = "cluster_k5",
  fs = 20
) # bouts_per_block = 30, arrange_by_shade = TRUE
plot_signal(
  vult_cl,
  c(acc_x, acc_y, acc_z),
  mode = "individuals",
  behaviour = "Flapping",
  shade_by = "cluster_k5",
  fs = 20
)
plot_signal(
  vult_cl,
  c(acc_x, acc_y, acc_z),
  mode = "behaviours",
  id = "202378",
  shade_by = "cluster_k5",
  fs = 20
)

# "clusters mode": one bird, arranged by cluster instead of behaviour
plot_signal(
  vult_cl,
  c(acc_x, acc_y, acc_z),
  mode = "behaviours",
  id = "202385",
  label_col = "cluster_k5",
  fs = 20
)
# one cluster, every bird
plot_signal(
  vult_cl,
  c(acc_x, acc_y, acc_z),
  mode = "individuals",
  behaviour = "2",
  label_col = "cluster_k5",
  fs = 20
)
plot_signal(
  vult_cl,
  c(acc_x, acc_y, acc_z),
  mode = "individuals",
  behaviour = "4",
  label_col = "cluster_k5",
  fs = 20
)
# Standing only, arranged by cluster (the three Standing types side by side)
plot_signal(
  filter(vult_cl, label == "Standing"),
  c(acc_x, acc_y, acc_z),
  mode = "behaviours",
  id = "202385",
  label_col = "cluster_k5",
  fs = 20
)

# ── 3. multimodality: check dip_stat / dip_p by eye ──────────────────────────
# chosen features, bars stacked by behaviour
plot_feature_dist(
  vulture_features,
  c("stat__acc_z__sd", "freq__acc_z__entropy", "stat__acc_y__mean"),
  scr = scr_vf,
  fill_by = "label"
)
# top 6 representatives by dip_stat, with fitted mixture components overlaid
plot_feature_dist(
  vulture_features,
  scr = scr_vf,
  top = 6,
  by = "dip_stat",
  gmm = TRUE
)
# one feature, one panel per bird, to check within_id_multimodal by eye
plot_feature_dist(
  vulture_features,
  "stat__acc_y__mean",
  scr = scr_vf,
  by_id = TRUE,
  fill_by = "label"
)
# chosen birds only, in the order given
plot_feature_dist(
  vulture_features,
  "stat__acc_y__mean",
  scr = scr_vf,
  by_id = TRUE,
  ids = c("202373", "202385", "3"),
  fill_by = "label"
)
# one bird (or several) pooled into one distribution
plot_feature_dist(
  vulture_features,
  c("stat__acc_y__mean", "stat__acc_z__sd"),
  ids = "202373",
  fill_by = "label"
)
# sd-type features: peaks hidden in a long tail often show on a log axis
plot_feature_dist(
  vulture_features,
  "stat__acc_z__sd",
  scale = "log",
  fill_by = "label"
)
# where the test and your eye may disagree: "significant" but tiny dips
odd <- scr_vf$summary |>
  filter(is_representative, dip_p < 0.01, dip_stat < 0.01) |>
  pull(feature)
plot_feature_dist(vulture_features, head(odd, 6), scr = scr_vf)

# ── 4. why is Standing split into three clusters? ────────────────────────────
scr_vf$assignments |>
  filter(label == "Standing") |>
  count(id, k5) |>
  pivot_wider(names_from = k5, values_from = n, values_fill = 0)

# check which individuals have backpacks or leg loops - is there a pattern?
vultures_tsbl |>
  as_tibble() |>
  filter(label == "Standing") |>
  distinct(id, bout, attachment) |>
  count(id, attachment)

# typical feature values of each Standing cluster (this run's cluster numbers)
standing_profile <- function(scr, clusters) {
  feat <- c(
    "stat__acc_x__sd",
    "stat__acc_y__sd",
    "stat__acc_z__sd",
    "stat__acc_x__mean",
    "stat__acc_y__mean",
    "stat__acc_z__mean",
    "orient__acc_x_acc_y_acc_z__pitch_mean",
    "orient__acc_x_acc_y_acc_z__roll_mean"
  )
  st <- scr$assignments |> filter(label == "Standing", k5 %in% clusters)
  bind_cols(st, vulture_features[st$.row, feat]) |>
    group_by(k5) |>
    summarise(n = n(), across(all_of(feat), median))
}
standing_profile(scr_vf, c(1, 3, 4))

# ── 5. vultures, z-score normalisation: does the Standing split change? ──────
tic()
scr_vf2 <- screen_features(vulture_features, norm_method = "zScore")
toc()
save_screen(scr_vf2, "vultures_zscore", k = 5)

scr_vf2
plot(scr_vf2, "stability")
plot(scr_vf2, "clusters", k = 5)
scr_vf2$assignments |>
  filter(label == "Standing") |>
  count(id, k5) |>
  pivot_wider(names_from = k5, values_from = n, values_fill = 0)
standing_profile(scr_vf2, c(1, 4, 5)) # pick this run's Standing clusters

# ── 6. quail ODBA (label-free) ───────────────────────────────────────────────
scr_q30 <- screen_features(
  read_tidy("features_quail_odba_30min"),
  label_col = NULL
)
save_screen(scr_q30, "quail_odba_30min")
scr_q30
