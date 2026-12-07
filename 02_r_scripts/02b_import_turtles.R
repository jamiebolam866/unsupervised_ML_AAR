# 02b_import_turtles.R — Jeantet et al. 2020 green turtles (BEBE formatted)
#                        -> unlabelled 2 s window tsibble (labels hidden)
#
# In:  TURTLE_DIR/clip_data/*.csv (BEBE, Hoffman et al. 2024; data from
#      Jeantet et al. 2020, R Soc Open Sci 7:200139). Left where it is, outside
#      this project: 1.3 GB would bloat git.
# Out: 01_tidy_data/turtles_tsbl.rds   2 s windows (40 samples at 20 Hz),
#                                      per-sample label kept as label_hidden
#                                      (NOT tracked in git: ~5.5 M rows;
#                                      rerun this script to rebuild it)
#      01_tidy_data/turtles_lab_tsbl.rds  the SAME windows plus each window's
#                                      label, for looking only (not in git)
#      03_plots/02b_import_turtles/    hours and behaviours per turtle
#
# The data: 13 immature green turtles, free-ranging, Martinique; CATS camera
# tags on the carapace (suction cups). 20 Hz acceleration (g), gyroscope and
# depth; we use the accelerometer only. BEBE grouped the 46 video-scored
# behaviours into 7 (Jeantet Supp. Table 2) plus "unknown" (unscored or
# rare). The recordings are continuous, so, as for the unlabelled cats, we
# cut windows without regard to behaviour and attach labels afterwards
# (window_labels() in 07_cluster.R; "unknown" windows are clustered but not
# scored).

source(here::here("02_r_scripts/00_setup.R"))
script <- "02b_import_turtles"
plot_dir <- out_dir("plots", script)

# ── settings ─────────────────────────────────────────────────────────────────
TURTLE_DIR <- path.expand(paste0(
  "~/Documents/Conservation and Career/Career/DPhil/Deakin x Druid GPS trackers/",
  "PhD/Data/Other's data/Jeantet - turtles/formatted_jeantet_turtles"
))
fs <- 20 # Hz
bout_s <- 2 # window length (s) -> 40 samples; try others for the window-length question

# Column order of the BEBE clip CSVs (dataset_metadata.yaml: clip_column_names)
# and the label codes (label_names; code 0 = unknown).
clip_cols <- c(
  "AccX",
  "AccY",
  "AccZ",
  "GyrX",
  "GyrY",
  "GyrZ",
  "Depth",
  "bebe_id",
  "label_code"
)
label_names <- c(
  "unknown",
  "breathing",
  "feeding",
  "gliding",
  "resting",
  "scratching",
  "staying_at_surface",
  "swimming"
)

# File -> turtle. File names are tag number + date, not turtle; the dates
# match Jeantet Supp. Table 1 (#1-#13). Checked against recording hours:
#   - 11/02/2019 has two turtles: CC-07-107 (5.2 h of data) is #9 (4.8 h of
#     video), CC-07-108 (2.35 h) is #10 (2.2 h).
#   - #12 (08/04/2019): one deployment cut into 3 files where the camera
#     stopped (raw README). 7.3 h of data vs 2.2 h of video in Supp. Table 1:
#     unresolved, but it is one turtle either way.
#   - #13 (13/05/2019): one deployment over two days, 13 and 14 May (15.5 h
#     of data vs 14.6 h of video). BEBE counts these as two individuals; we
#     count one turtle.
# `part` orders a turtle's files in time.
clips <- tibble::tribble(
  ~clip                   , ~turtle , ~part ,
  "CC-07-47_14-02-2018"   ,       1 ,     1 ,
  "CC-07-59_20-05-2018"   ,       2 ,     1 ,
  "CC-07-48_22-05-2018"   ,       3 ,     1 ,
  "CC-07-48_26-05-2018"   ,       4 ,     1 ,
  "CC-07-48_04-10-2018"   ,       5 ,     1 ,
  "CC-07-48_06-10-2018"   ,       6 ,     1 ,
  "CC-07-48_08-10-2018"   ,       7 ,     1 ,
  "CC-07-48_10-10-2018"   ,       8 ,     1 ,
  "CC-07-107_11-02-2019"  ,       9 ,     1 ,
  "CC-07-108_11-02-2019"  ,      10 ,     1 ,
  "CC-07-48_18-02-2019"   ,      11 ,     1 ,
  "CC-07-48_08-04-2019_1" ,      12 ,     1 ,
  "CC-07-48_08-04-2019_2" ,      12 ,     2 ,
  "CC-07-48_08-04-2019_3" ,      12 ,     3 ,
  "CC-07-115_13-05-2019"  ,      13 ,     1 ,
  "CC-07-115_14-05-2019"  ,      13 ,     2
) |>
  mutate(
    id = sprintf("T%02d", turtle), # T01 ... T13
    date = as.Date(
      stringr::str_extract(clip, "\\d{2}-\\d{2}-\\d{4}"),
      format = "%d-%m-%Y"
    )
  )

# ── 1. load (accelerometer and label only) ───────────────────────────────────
read_clip <- function(clip) {
  vroom::vroom(
    file.path(TURTLE_DIR, "clip_data", paste0(clip, ".csv")),
    col_names = clip_cols,
    col_select = c(AccX, AccY, AccZ, label_code),
    col_types = vroom::cols(.default = "d"),
    progress = FALSE
  ) |>
    mutate(clip = clip, sample = row_number())
}
tic("read")
turtles_raw <- map(clips$clip, read_clip) |> list_rbind()
toc()

# Times. The BEBE files carry no clock time, only the date in the file name
# and the 20 Hz sample order, so times here are synthetic: each file starts
# at midnight of its date, and a turtle's later parts on the same date start
# 60 s after the previous part ends (a gap, so no window spans two files).
# Use them for order and gaps only, not for time of day.
starts <- turtles_raw |>
  count(clip, name = "n") |>
  left_join(clips, by = "clip") |>
  arrange(id, part) |>
  mutate(offset_s = cumsum(lag(n / fs + 60, default = 0)), .by = c(id, date))
turtles <- turtles_raw |>
  left_join(starts |> select(clip, id, part, date, offset_s), by = "clip") |>
  mutate(
    time = as.POSIXct(date, tz = "UTC") + offset_s + (sample - 1) / fs,
    id = factor(id),
    attachment = "carapace",
    label_hidden = label_names[label_code + 1]
  ) |>
  select(
    id,
    time,
    acc_x = AccX,
    acc_y = AccY,
    acc_z = AccZ,
    attachment,
    clip,
    label_hidden
  ) |>
  arrange(id, time)
rm(turtles_raw)

# ── 2. check against Jeantet Supp. Table 1 ───────────────────────────────────
hours <- turtles |>
  summarise(
    hours = n() / fs / 3600,
    files = n_distinct(clip),
    unknown = mean(label_hidden == "unknown"),
    .by = id
  )
hours # T01 1.75 h ... T13 15.5 h; unknown 4-55% per file

p_beh <- turtles |>
  count(id, label_hidden) |>
  mutate(hours = n / fs / 3600) |>
  ggplot(aes(id, hours, fill = label_hidden)) +
  geom_col() +
  scale_fill_brewer(palette = "Dark2") +
  labs(
    x = "Turtle (Jeantet Supp. Table 1 number)",
    y = "Hours",
    fill = "Behaviour",
    title = "Green turtles: hours of data and behaviours per turtle",
    subtitle = "BEBE's 7 behaviours plus unknown (not scored). Resting and swimming dominate; breathing and scratching are rare."
  ) +
  theme_bw()
p_beh
ggsave(
  file.path(plot_dir, "hours_per_turtle.png"),
  p_beh,
  width = 9,
  height = 5
)

# ── 3. windows (as if we had no labels) ──────────────────────────────────────
# Cut without regard to behaviour, as in the wild: runs split only at time
# gaps (between files), then chopped into fixed 2 s windows.
tic("windows")
turtles_tsbl <- turtles |>
  add_segments(min_gap_s = 2, label_col = NULL) |>
  make_bouts(min_gap_s = 2, duration_s = bout_s, fs = fs)
toc()

any(has_gaps(turtles_tsbl)$.gaps) # should be FALSE
n_distinct(turtles_tsbl$id) # 13
n_distinct(turtles_tsbl$bout) # windows

p_bouts <- plot_bout_counts(turtles_tsbl)
p_bouts
ggsave(
  file.path(plot_dir, "windows_per_turtle.png"),
  p_bouts,
  width = 8,
  height = 4
)

plot_signal(turtles_tsbl, acc_x:acc_z, mode = "time", id = "T01", fs = fs)

# ── 3b. the same windows with their labels (for looking, not for clustering) ─
# Each window gets its majority label (`label`) and the share of its samples
# with that label (`purity`), from window_labels(). Same windows and bout
# numbers as turtles_tsbl, so clusters from 07_cluster.R can be added to it
# with add_clusters() and checked against the labels in plot_signal().
# Kept as a separate object so the feature table (04_features.R, made from
# turtles_tsbl) never carries labels. Unlike cats_tsbl, which is cut BY
# behaviour into different windows, this one matches the clustered windows.
tic("window labels")
turtles_lab_tsbl <- turtles_tsbl |>
  left_join(window_labels(turtles_tsbl), by = c("id", "bout"))
toc()
turtles_lab_tsbl |>
  as_tibble() |>
  distinct(id, bout, label) |>
  count(label) # windows per behaviour; "unknown" = mostly unscored

# all three plot_signal() modes now work
plot_signal(
  turtles_lab_tsbl,
  acc_x:acc_z,
  mode = "behaviours",
  id = "T02",
  fs = fs
)
plot_signal(
  turtles_lab_tsbl,
  acc_x:acc_z,
  mode = "individuals",
  behaviour = "breathing",
  bouts_per_block = 20,
  fs = fs
)

plot_signal(
  turtles_lab_tsbl,
  acc_x:acc_z,
  mode = "individuals",
  behaviour = "swimming",
  bouts_per_block = 20,
  fs = fs
)

# Checking clusters against labels, after 07_cluster.R (example K = 5):
# res <- read_tidy("pipeline_turtles_laplacian")
# x <- add_clusters(read_tidy("turtles_lab_tsbl"), res$cl, k = 5)
# # one turtle's windows grouped by behaviour, shaded by cluster
# plot_signal(x, acc_x:acc_z, mode = "behaviours", id = "T02", shade_by = "cluster_k5", fs = 20)
# # one behaviour across turtles: which clusters does breathing land in?
# plot_signal(x, acc_x:acc_z, mode = "individuals", behaviour = "breathing",
#             shade_by = "cluster_k5", bouts_per_block = 20, arrange_by_shade = TRUE, fs = 20)
# # the other way round: grouped by cluster, shaded by behaviour
# plot_signal(x, acc_x:acc_z, mode = "behaviours", id = "T02",
#             label_col = "cluster_k5", shade_by = "label", fs = 20)

# ── 4. save ──────────────────────────────────────────────────────────────────
save_tidy(turtles_tsbl, "turtles_tsbl")
save_tidy(turtles_lab_tsbl, "turtles_lab_tsbl")
