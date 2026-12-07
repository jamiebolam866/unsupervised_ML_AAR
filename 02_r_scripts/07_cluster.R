# 07_cluster.R — the thin pipeline: features -> clusters -> scores -> names
#
# One representation (Nathan + Wavelet features while we develop; set
# FEATURE_SETS) and one algorithm (k-means), on two datasets, end to end. Its job is to
# prove that the stages fit together; the comparisons (stage A:
# representations, stage B: algorithms) reuse exactly these calls in a loop.
#
# In:  01_tidy_data/features_vultures.rds, features_cats_unlab.rds,
#      features_turtles.rds (04_features.R)
#      01_tidy_data/cats_unlab_tsbl.rds, turtles_tsbl.rds (hidden labels)
# Out (<run> = RUN_NAME, so runs with different settings don't overwrite
# each other):
#      01_tidy_data/pipeline_<dataset>_<run>.rds  every stage's output
#      03_plots/07_cluster/<dataset>/<run>/       plots and CSVs per dataset
#      03_plots/07_cluster/rules_all_<run>.csv    what each K rule cost, all datasets
#
# The six stages and the table each hands on (README.md, "The thin pipeline"):
#   1 Data            windows table   01-03 scripts (one row per sample)
#   2 Representation  feature table   04_features.R (one row per window)
#   3 Select          feature list    select_features()
#   4 Cluster         assignments     cluster_bouts()
#   5 Evaluate        score table     evaluate_clusters(), rf_ceiling()
#   6 Interpret       named clusters  cluster_profiles(), name_clusters()
# Labels are read in stage 5 only.

source(here::here("02_r_scripts/00_setup.R"))
script <- "07_cluster"

# ── settings ─────────────────────────────────────────────────────────────────
K_RANGE <- 1:12 # K = 1 lets the gap statistic say "one group"
NORM <- "RobustSigmoid" # as screen_features(); try "zScore" too
FEATURE_SETS <- c("nathan", "wavelet") # while developing; NULL = every feature
N_FEATURES <- "stable" # "stable" = chosen by stability; or a number; Inf = all
RELEVANCE <- "laplacian" # how features are ranked: "laplacian" or "mcfs" (needs glmnet)
RUN_NAME <- RELEVANCE # names this run's outputs; change it when you change other settings too
CLEAN_PLOTS <- TRUE # empty this run's plot folder first, so every file there is from this run

datasets <- list(
  # # pre-cut 5 s bouts, labels per bout; not continuous, so no persistence
  # vultures = list(
  #   features = "features_vultures",
  #   tsbl = "vultures_tsbl", # the windows the features came from
  #   labels = NULL, # labels are already in the feature table (column `label`)
  #   order_cols = NULL,
  #   min_purity = NULL
  # ),
  # # 2 s windows cut without regard to behaviour (wild-like); labels are
  # # attached afterwards from the hidden per-sample labels
  # cats = list(
  #   features = "features_cats_unlab",
  #   tsbl = "cats_unlab_tsbl",
  #   labels = "cats_unlab_tsbl", # -> window_labels(): majority label + purity
  #   order_cols = "segment", # consecutive windows within a run -> persistence
  #   min_purity = NULL # e.g. 0.8 to score only fairly pure windows
  # ),
  # green turtles (Jeantet et al. 2020, BEBE): continuous, 2 s windows cut
  # without regard to behaviour, ~139,000 windows from 13 turtles. Windows
  # mostly "unknown" (not scored by BEBE) are clustered but not scored.
  turtles = list(
    features = "features_turtles",
    tsbl = "turtles_tsbl",
    labels = "turtles_tsbl",
    order_cols = "segment",
    min_purity = NULL,
    drop_labels = "unknown" # labels left out of the scores
  )
)

results <- list()

for (ds in names(datasets)) {
  s <- datasets[[ds]]
  plot_dir <- out_dir("plots", script, ds, RUN_NAME)
  rds_name <- paste0("pipeline_", ds, "_", RUN_NAME)
  if (CLEAN_PLOTS) {
    unlink(list.files(plot_dir, full.names = TRUE)) # old runs stay in git history
  }
  message("\n==== ", ds, " ====")
  tic(ds)

  # ── stage 2: the feature table (made in 04_features.R) ─────────────────────
  feats <- read_tidy(s$features)

  # ── stage 3: select features (no labels used) ───────────────────────────
  # 1 rank by relevance (Laplacian score or MCFS), 2 skip near-copies of a more
  # relevant feature, 3 keep the fewest whose clusters are as stable across
  # individuals as the best. Features varying mostly between individuals are
  # flagged (id_share), not removed. See ?select_features in cluster_bouts.R.
  selected <- select_features(
    feats,
    feature_set = FEATURE_SETS,
    n = N_FEATURES,
    relevance = RELEVANCE,
    norm_method = NORM,
    seed = SEED
  )
  print(selected)

  # ── stage 4: cluster at every K, and let each label-free rule pick K ───────
  cl <- cluster_bouts(
    feats,
    selected,
    k = K_RANGE,
    norm_method = NORM,
    seed = SEED
  )
  print(cl)

  # ── stage 5: evaluate (the only stage that reads labels) ───────────────────
  labs <- if (is.null(s$labels)) NULL else window_labels(read_tidy(s$labels))
  if (!is.null(s$drop_labels)) {
    labs$label[labs$label %in% s$drop_labels] <- NA # clustered, not scored
  }
  ceil <- rf_ceiling(
    feats,
    selected,
    labels = labs,
    min_purity = s$min_purity,
    seed = SEED
  )
  # did the label-free choice of how many features land where the labels
  # would have put it? (only with N_FEATURES = "stable")
  sel_check <- if (is.null(selected$n_curve)) {
    NULL
  } else {
    evaluate_selection(
      selected,
      feats,
      labels = labs,
      k = K_RANGE, # 2-12: also shows over-cluster-then-name
      dataset = ds,
      seed = SEED
    )
  }
  ev <- evaluate_clusters(
    cl,
    labels = labs,
    min_purity = s$min_purity,
    order_cols = s$order_cols,
    ceiling = ceil,
    dataset = ds
  )
  print(ev)

  # ── stage 6: interpret at the default K (largest K any rule picked) ────────
  k_show <- .default_k(cl)
  prof <- cluster_profiles(cl, feats, k = k_show)
  print(prof, width = Inf)

  # ── save ───────────────────────────────────────────────────────────────────
  results[[ds]] <- list(
    selected = selected,
    sel_check = sel_check,
    cl = cl,
    ev = ev,
    ceiling = ceil,
    profiles = prof
  )
  save_tidy(results[[ds]], rds_name)

  # the seven questions in plain sentences (README "Reading the outputs");
  # also saved as summary.txt: start there
  summary_txt <- summarise_pipeline(
    results[[ds]],
    dataset = ds,
    tsbl_name = s$tsbl,
    rds_name = rds_name
  )
  writeLines(summary_txt, file.path(plot_dir, "summary.txt"))

  write_csv(selected$ranking, file.path(plot_dir, "feature_ranking.csv"))
  if (!is.null(sel_check)) {
    write_csv(sel_check, file.path(plot_dir, "n_features_check.csv"))
    ggsave(
      file.path(plot_dir, "n_features.png"),
      plot_selection_check(
        sel_check,
        title = paste0(ds, ": how many features?")
      ),
      width = 7,
      height = 9
    )
  }
  write_csv(ev$scores, file.path(plot_dir, "scores_by_k.csv"))
  write_csv(ev$rules, file.path(plot_dir, "rules.csv"))
  write_csv(prof, file.path(plot_dir, paste0("profiles_k", k_show, ".csv")))
  ggsave(
    file.path(plot_dir, "k_rules.png"),
    plot(cl, "k"),
    width = 7,
    height = 10
  )
  ggsave(
    file.path(plot_dir, "scores_by_k.png"),
    plot(ev, "k"),
    width = 8,
    height = 8
  )
  ggsave(
    file.path(plot_dir, paste0("confusion_k", k_show, ".png")),
    plot(ev, "confusion"),
    width = 9,
    height = 5
  )
  ggsave(
    file.path(plot_dir, paste0("recall_k", k_show, ".png")),
    plot(ev, "recall"),
    width = 7,
    height = 4
  )
  ggsave(
    file.path(plot_dir, paste0("profiles_k", k_show, ".png")),
    plot_profiles(
      prof,
      title = paste0(
        ds,
        ": what does each cluster look like? (K = ",
        k_show,
        ")"
      )
    ),
    width = 10,
    height = 1.5 + 0.45 * nrow(prof)
  )
  toc()
}

# ── all datasets: what did each label-free choice of K cost? ─────────────────
rules_all <- bind_rows(lapply(results, \(r) r$ev$rules)) |>
  mutate(run = RUN_NAME, .after = "dataset") |>
  left_join(
    bind_rows(lapply(names(results), \(d) {
      mutate(results[[d]]$ceiling$scores, dataset = d)
    })) |>
      select(dataset, rf_macro_f1 = macro_f1, rf_ari = ari),
    by = "dataset"
  )
rules_all
write_csv(
  rules_all,
  file.path(out_dir("plots", script), paste0("rules_all_", RUN_NAME, ".csv"))
)
BRRR::skrrrahh("soulja")

# ── look at the clusters in the signal ───────────────────────────────────────
# (interactive; reload a finished run with read_tidy("pipeline_vultures_laplacian"))
res <- read_tidy(paste0("pipeline_vultures_", RUN_NAME))
plot(res$ev, "confusion", k = 4) # any K that was fitted
plot(res$ev, "confusion", k = 5)
plot(res$ev, "confusion", k = 6)
vult_cl <- add_clusters(read_tidy("vultures_tsbl"), res$cl) # default K
plot_signal(
  vult_cl,
  c(acc_x, acc_y, acc_z),
  mode = "behaviours",
  id = "202373",
  shade_by = names(vult_cl)[ncol(vult_cl)], # the cluster column just added
  fs = 20
)

# ── name and merge clusters (after looking at profiles and signal) ───────────
# The names come from YOU looking at plot_profiles() and plot_signal(), not
# from the labels. Clusters given the same name are merged. Example only:
# named <- name_clusters(res$cl, k = res$ev$settings$default_k,
#                        names = c(`1` = "still", `2` = "still", `3` = "soar", ...))
# time_budget(named)
