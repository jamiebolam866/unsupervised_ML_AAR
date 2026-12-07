# 01_import_vultures.R — Vaadia et al. 2025 griffon vulture training data
#                        -> tidy multivariate tsibble
#
# In:  00_raw_data/vulture_training_dataset.csv
# Out: 01_tidy_data/vultures_tsbl.rds
#      03_plots/01_import_vultures/bouts_per_id.png
#
# The data are already cut into labelled bouts (segments). We reshape them into
# the common tsibble format so every later step works the same way for every
# dataset: one row per sample, key = c(id, bout), index = sample_in_bout.

source(here::here("02_r_scripts/00_setup.R"))
script <- "01_import_vultures"
plot_dir <- out_dir("plots", script)

# ── 1. load ──────────────────────────────────────────────────────────────────
vultures <- vroom::vroom(here("00_raw_data/vulture_training_dataset.csv"))

glimpse(vultures)
n_distinct(vultures$device_id)

# data structure:
# bout_id      - each unique segment
# device_id    - individual id (32 tags on 31 birds: one bird was re-tagged)
# harness      - device attachment style (backpack / legloop)
# observed_beh - labelled behaviour
# acc_x_1:100  - one column per sample; 20 Hz, so each segment is 5 s long
# acc_y, acc_z - same as above
# their own pre-computed features are dropped: we recompute them reproducibly
# (feature set "vaadia" in calc_features()).

# time is not explicit in this dataset, so the index is the sample number
# within each bout.

# ── 2. reshape to a tsibble ──────────────────────────────────────────────────
fs <- 20 # Hz; 100 samples per bout = 5 s
vultures_long <- vultures |>
  select(
    id = device_id,
    bout = bout_id,
    attachment = harness,
    label = observed_beh,
    matches("^acc_[xyz]_\\d+$")
  ) |>
  pivot_longer(
    cols = matches("^acc_[xyz]_\\d+$"),
    names_to = c(".value", "sample_in_bout"),
    names_pattern = "(acc_[xyz])_(\\d+)"
  ) |>
  mutate(
    id = as.factor(id),
    sample_in_bout = as.integer(sample_in_bout),
    t_in_bout = (sample_in_bout - 1) / fs # seconds within the bout
  ) |>
  relocate(id, bout, sample_in_bout, t_in_bout, acc_x, acc_y, acc_z, attachment, label)

vultures_tsbl <- as_tsibble(vultures_long, key = c(id, bout), index = sample_in_bout)
vultures_tsbl

# ── 3. checks ────────────────────────────────────────────────────────────────
nrow(vultures_tsbl) == nrow(vultures) * 100 # 578,300 expected
any(has_gaps(vultures_tsbl)$.gaps)          # should be FALSE
count(vultures, device_id, bout_id) |> filter(n > 1) # should return 0 rows
# if this final check returns rows, bout_id is not unique within a device:
# as_tsibble() would error on duplicate key-index pairs, and bout would need
# to be made unique first, e.g. with consecutive_id() per device

# ── 4. explore ───────────────────────────────────────────────────────────────
n_distinct(vultures_tsbl$id)

# bouts per individual, and per individual x behaviour
bouts <- vultures_tsbl |> as_tibble() |> distinct(id, bout, label)
bouts |> count(id, name = "n_bouts", sort = TRUE)
bouts |>
  count(id, label, name = "n_bouts") |>
  pivot_wider(names_from = label, values_from = n_bouts)

# stacked bar chart + total bouts per individual
p_bouts <- plot_bout_counts(vultures_tsbl)
p_bouts
ggsave(file.path(plot_dir, "bouts_per_id.png"), p_bouts, width = 10, height = 6)

# signals with plot_signal(): three modes, any number of data streams
# 1) time mode: one individual's data over time (bouts stitched together)
# 2) behaviours mode: one individual, arranged by behaviour (needs labels)
# 3) individuals mode: one behaviour, across all individuals
plot_signal(vultures_tsbl, acc_x, mode = "time", id = "202367", fs = fs)
plot_signal(vultures_tsbl, c(acc_x, acc_y, acc_z), id = "202367", fs = fs)
plot_signal(vultures_tsbl, c(acc_x, acc_y, acc_z), mode = "behaviours", id = "202367", fs = fs)
plot_signal(vultures_tsbl, c(acc_x, acc_y, acc_z), mode = "behaviours", id = "202378", fs = fs)
plot_signal(vultures_tsbl, acc_x:acc_z, mode = "individuals", behaviour = "Standing", fs = fs)
plot_signal(vultures_tsbl, acc_x:acc_z, mode = "individuals", behaviour = "Flapping", fs = fs)
plot_signal(vultures_tsbl, acc_x:acc_z, mode = "individuals", behaviour = "Soaring", fs = fs)

# attachment type per individual (backpack = Spanish captive birds 1-6,
# legloop = Israeli birds 202xxx)
vultures_tsbl |> as_tibble() |> distinct(id, attachment) |> count(attachment)

# ── 5. save ──────────────────────────────────────────────────────────────────
save_tidy(vultures_tsbl, "vultures_tsbl")
