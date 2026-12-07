# 02_import_cats.R — Dunford et al. cat collar data (continuous, calibrated)
#                    -> labelled and unlabelled bout tsibbles
#
# In:  00_raw_data/Dunford_et_al._Cats_calibrated_data.csv
# Out: 01_tidy_data/cats_tsbl.rds        labelled bouts (2 s, 40 Hz)
#      01_tidy_data/cats_unlab_tsbl.rds  the same data with labels ignored
#      03_plots/02_import_cats/bouts_per_id.png, bouts_per_id_unlabelled.png
#
# Unlike the vultures, these are continuous recordings, so we cut them into
# bouts ourselves:
#   add_segments()  finds contiguous runs per individual: a new run starts at a
#                   time gap >= min_gap_s or (with labels) a change of label
#   make_bouts()    chops each run into fixed-length bouts and drops the
#                   leftover partial bout at the end of each run

source(here::here("02_r_scripts/00_setup.R"))
script <- "02_import_cats"
plot_dir <- out_dir("plots", script)

fs <- 40          # Hz
bout_s <- 2       # bout length (s) -> 80 samples
min_gap_s <- 5    # a gap at least this long starts a new run

# ── 1. load ──────────────────────────────────────────────────────────────────
cats_raw <- vroom::vroom(here("00_raw_data/Dunford_et_al._Cats_calibrated_data.csv"))
glimpse(cats_raw)
# recordings span ~2-5 pm of a single afternoon: time of day only, no date

cats <- cats_raw |>
  select(id = ID, time = Time, acc_x = AccX, acc_y = AccY, acc_z = AccZ, label = Behaviour) |>
  mutate(id = as.factor(id), attachment = "collar") |>
  relocate(attachment, .before = label) |>
  arrange(id, time)

# ── 2. labelled bouts ────────────────────────────────────────────────────────
cats_tsbl <- cats |>
  add_segments(min_gap_s = min_gap_s, label_col = "label") |>
  make_bouts(min_gap_s = min_gap_s, duration_s = bout_s, fs = fs)

any(has_gaps(cats_tsbl)$.gaps) # should be FALSE
n_distinct(cats_tsbl$id)

bouts <- cats_tsbl |> as_tibble() |> distinct(id, bout, label)
bouts |> count(id, name = "n_bouts", sort = TRUE)
bouts |>
  count(id, label, name = "n_bouts") |>
  pivot_wider(names_from = label, values_from = n_bouts)

p_bouts <- plot_bout_counts(cats_tsbl)
p_bouts
ggsave(file.path(plot_dir, "bouts_per_id.png"), p_bouts, width = 10, height = 6)

plot_signal(cats_tsbl, c(acc_x, acc_y, acc_z), mode = "behaviours", id = "M1", fs = fs)
plot_signal(cats_tsbl, acc_x:acc_z, mode = "individuals", behaviour = "Trot", fs = fs)

# ── 3. unlabelled bouts (as if we had no labels) ─────────────────────────────
# Windows cut without regard to behaviour, as in the wild: add_segments() only
# splits at time gaps (label_col = NULL), which make_bouts() also does itself.
# The per-sample label is kept as `label_hidden`, used ONLY to score clusters
# afterwards (window_labels() in 07_cluster.R). Because it changes within some
# bouts, calc_features() drops it from the feature table.
cats_unlab <- cats |> rename(label_hidden = label)
cats_unlab_tsbl <- cats_unlab |>
  add_segments(min_gap_s = 2, label_col = NULL) |>
  make_bouts(min_gap_s = 2, duration_s = bout_s, fs = fs)

any(has_gaps(cats_unlab_tsbl)$.gaps) # should be FALSE
n_distinct(cats_unlab_tsbl$id)

p_bouts_unlab <- plot_bout_counts(cats_unlab_tsbl)
p_bouts_unlab
ggsave(file.path(plot_dir, "bouts_per_id_unlabelled.png"), p_bouts_unlab, width = 10, height = 4)

plot_signal(cats_unlab_tsbl, acc_x:acc_z, mode = "time", id = "F1", fs = fs)

# ── 4. save ──────────────────────────────────────────────────────────────────
save_tidy(cats_tsbl, "cats_tsbl")
save_tidy(cats_unlab_tsbl, "cats_unlab_tsbl")
