# 04_features.R — bout-level features for every dataset (calc_features())
#
# In:  01_tidy_data/vultures_tsbl.rds, cats_tsbl.rds, cats_unlab_tsbl.rds,
#      turtles_tsbl.rds (02b_import_turtles.R),
#      quail_odba_<grid>_tsbl.rds (01-03 import scripts)
# Out: 01_tidy_data/features_<dataset>.rds   one row per bout, feature columns
#                                            <family>__<stream>__<feature>
#      03_plots/04_features/winlen_*.png      DBA window sensitivity
#      03_plots/04_features/costs_*.png/.csv  time per window per feature set
#
# Saved as .rds so the "feature_info" attribute (which sets each feature
# belongs to) survives; CSV would drop it.
# Run the sections you need: each dataset is independent.

source(here::here("02_r_scripts/00_setup.R"))
script <- "04_features"
plot_dir <- out_dir("plots", script)

# every published accelerometer feature set we have (see feature_sets())
acc_sets <- c(
  "catch22", "rabc_time2", "rabc_freq", "yu_full", "yu_reduced",
  "collins", "harvey_carroll", "arrieta", "eikelboom", "vaadia", "webb",
  "nathan", "wavelet"
)

# what a set contains
feature_sets("eikelboom")
feature_sets("catch22")
feature_sets("yu_full")
feature_sets("yu_reduced")
feature_sets("rabc_time2")
feature_sets("harvey_carroll")
feature_sets("vaadia")
feature_sets("webb") # Webb et al. 2026; some definitions are ours, see calc_features.R
feature_sets("nathan") # Nathan et al. 2012, the BEBE "Nathan" set
feature_sets("wavelet") # Sakamoto et al. 2009, the BEBE "Wavelet" set (wavelet_w0, wavelet_cmax_s)

# which tag axis is which body axis (sway = side to side, surge = forward-back,
# heave = up-down). Role names are free text: a gyroscope would use roll,
# pitch and yaw. sign = -1 flips an axis before computing.
acc_sensors <- tibble::tribble(
  ~sensor, ~type,           ~column, ~role,   ~sign,
  "acc",   "accelerometer", "acc_x", "sway",  1,
  "acc",   "accelerometer", "acc_y", "surge", 1,
  "acc",   "accelerometer", "acc_z", "heave", 1
)
# same mapping for vultures and cats for now (cat collar roles still unchecked)
vulture_sensors <- acc_sensors
cats_sensors <- acc_sensors

# ── 1. vultures ──────────────────────────────────────────────────────────────
vultures_tsbl <- read_tidy("vultures_tsbl")

tic()
vulture_features <- calc_features(
  vultures_tsbl,
  c(acc_x, acc_y, acc_z),
  feature_set = acc_sets,
  catch24 = TRUE,
  sensors = vulture_sensors,
  winlen_dba_s = 1, # 1 s moving window for static/dynamic acceleration (= rabc's winlen_dba = 21)
  fs = 20,
  seed = SEED
)
toc() # ~15 s
BRRR::skrrrahh("soulja")
save_tidy(vulture_features, "features_vultures")

# DBA window sensitivity: how much do ODBA and its separation of behaviours
# depend on the smoothing window? (res$overview: one row per window)
res <- winlen_sensitivity(vultures_tsbl, fs = 20, winlen_s = c(0.25, 0.5, 0.75, 1, 1.5, 2, 3), ref_s = 1)
res$overview
res$plots$separation # also $odba_by_label, $stability_cost
ggsave(file.path(plot_dir, "winlen_vultures_separation.png"), res$plots$separation, width = 9, height = 5)

# ── 2. cats (labelled and unlabelled) ────────────────────────────────────────
cats_tsbl <- read_tidy("cats_tsbl")
cats_unlab_tsbl <- read_tidy("cats_unlab_tsbl")

tic()
cats_lab_features <- calc_features(
  cats_tsbl, c(acc_x, acc_y, acc_z),
  feature_set = acc_sets, sensors = cats_sensors,
  winlen_dba_s = 1, fs = 40, catch24 = TRUE, seed = SEED
)
cats_unlab_features <- calc_features(
  cats_unlab_tsbl, c(acc_x, acc_y, acc_z),
  feature_set = acc_sets, sensors = cats_sensors,
  winlen_dba_s = 1, fs = 40, catch24 = TRUE, seed = SEED
)
toc()
BRRR::skrrrahh("liljon")
save_tidy(cats_lab_features, "features_cats")
save_tidy(cats_unlab_features, "features_cats_unlab")

res_cats <- winlen_sensitivity(cats_tsbl, fs = 40, winlen_s = c(0.25, 0.5, 0.75, 1, 1.25, 1.5, 1.75, 2), ref_s = 1)
res_cats$overview
res_cats$plots$separation
ggsave(file.path(plot_dir, "winlen_cats_separation.png"), res_cats$plots$separation, width = 9, height = 5)

# ── 2b. green turtles (unlabelled 2 s windows) ───────────────────────────────
# ~139,000 windows, so only the two sets the pipeline uses for now (Nathan +
# Wavelet, ~15-20 min); add sets later if needed. The features file is ~80 MB
# and NOT tracked in git (.gitignore): rerun this section to rebuild it.
# Axis roles: CATS tags, assumed x = forward (surge), y = side (sway), z =
# dorso-ventral (heave), as Jeantet et al.'s scripts treat them; only the
# orientation features depend on this.
turtle_sensors <- tibble::tribble(
  ~sensor, ~type,           ~column, ~role,   ~sign,
  "acc",   "accelerometer", "acc_x", "surge", 1,
  "acc",   "accelerometer", "acc_y", "sway",  1,
  "acc",   "accelerometer", "acc_z", "heave", 1
)
turtles_tsbl <- read_tidy("turtles_tsbl")
tic("turtle features")
turtle_features <- calc_features(
  turtles_tsbl,
  c(acc_x, acc_y, acc_z),
  feature_set = c("nathan", "wavelet"),
  sensors = turtle_sensors,
  winlen_dba_s = 1,
  fs = 20,
  seed = SEED
)
toc()
save_tidy(turtle_features, "features_turtles")
rm(turtles_tsbl)

# ── 3. quail ODBA ────────────────────────────────────────────────────────────
# One stream (ODBA, already a summary computed on the tag), so only the
# per-stream sets apply: stats, catch22 and eikelboom (time + frequency
# features). The accelerometer sets need raw x/y/z axes.
# fs = samples per second of the grid (e.g. 1 / 1800 for 30 min), so the
# frequency features come out in Hz; x 3600 for cycles per hour.
quail_grids <- c(odba_30min = 30, odba_10min = 10, odba_1min = 1) # grid length (min)

for (g in names(quail_grids)) {
  tsbl <- read_tidy(paste0("quail_", g, "_tsbl"))
  feats <- calc_features(
    tsbl, odba,
    feature_set = c("stats", "catch22", "eikelboom"),
    catch24 = TRUE,
    fs = 1 / (quail_grids[[g]] * 60),
    seed = SEED
  )
  save_tidy(feats, paste0("features_quail_", g))
}

# ── 4. what does each feature set cost? ──────────────────────────────────────
# Time per window for every set (median of 3 runs on ~200 windows), and what
# its features need on a tag: running (nothing stored) < short_buffer <
# full_window < fft < wavelet < catch22. See feature_costs.R. R timings are a
# proxy for a tag; compare sets with each other on the same computer.
cost_dir <- out_dir("plots", "04_features") # explicit: other scripts reuse `plot_dir`
for (ds in c("vultures", "cats")) {
  costs <- feature_costs(
    read_tidy(paste0(ds, "_tsbl")),
    c(acc_x, acc_y, acc_z),
    sensors = acc_sensors,
    fs = if (ds == "vultures") 20 else 40,
    winlen_dba_s = 1,
    catch24 = TRUE,
    seed = SEED
  )
  print(costs, width = Inf)
  write_csv(costs, file.path(cost_dir, paste0("costs_", ds, ".csv")))
  ggsave(
    file.path(cost_dir, paste0("costs_", ds, ".png")),
    plot_feature_costs(costs, paste0(str_to_title(ds), ": cost per feature set")),
    width = 8,
    height = 6
  )
}

# ── 5. examples: custom features ─────────────────────────────────────────────
# Any function of one stream, or cross_feature() for several streams at once
# (window = TRUE passes the DBA smoothing window as the last argument).
# calc_features(vultures_tsbl, acc_x, feature_set = "catch22",
#               features = list(mean = mean, sd = sd))
# calc_features(vultures_tsbl, c(acc_x, acc_y, acc_z), feature_set = NULL,
#               features = list(mean = mean, range = \(v) max(v) - min(v)))
# calc_features(
#   vultures_tsbl, c(acc_x, acc_y, acc_z),
#   feature_set = NULL, winlen_dba_s = 1, fs = 20,
#   features = list(
#     mean = mean,
#     odba = cross_feature(
#       c("acc_x", "acc_y", "acc_z"),
#       function(x, y, z, winlen) {
#         sba <- function(v) roll_static(v, winlen)
#         mean(abs(x - sba(x)) + abs(y - sba(y)) + abs(z - sba(z)), na.rm = TRUE)
#       },
#       window = TRUE
#     )
#   )
# )
