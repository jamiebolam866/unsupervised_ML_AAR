# 03_import_quail.R — stubble quail ODBA (Druid tags) -> bout tsibbles on
#                     three regular grids
#
# In:  00_raw_data/quail/odba_native.rds   copied from the stubble_quail project
#                                          (see 00_raw_data/quail/SOURCE.md)
# Out: 01_tidy_data/quail_odba_30min_tsbl.rds   all birds, 30-min grid, day bouts
#      01_tidy_data/quail_odba_10min_tsbl.rds   birds with <= 10-min epochs, 6-h bouts
#      01_tidy_data/quail_odba_1min_tsbl.rds    1554's 1-min period, 1-h bouts
#      03_plots/03_import_quail/epochs.png, bouts_per_id_<grid>.png
#
# Each ODBA value is already a summary of the raw acceleration, computed on
# the tag over one epoch. Epoch length varies (1, 2, 5, 10, 30, 60 min) with
# tag model, battery and settings. Features depend on the sampling interval,
# so each analysis uses one regular grid:
#   * native values are averaged onto the grid, using only epochs no longer
#     than the grid step; gaps of 1-2 steps filled by interpolation
#     (odba_to_grid())
#   * the grid is cut into clock-aligned bouts, keeping complete bouts only
#     (grid_to_bouts()); bouts never span a gap or a change of interval.
# Change the grid, bout length or coverage threshold in `quail_grids` below.
# To update the data: re-copy odba_native.rds from stubble_quail and rerun.

source(here::here("02_r_scripts/00_setup.R"))
script <- "03_import_quail"
plot_dir <- out_dir("plots", script)

# ── settings ─────────────────────────────────────────────────────────────────
#   grid_min      grid spacing (min)
#   bout_h        bout length (h); must divide 24
#   min_coverage  keep grid bins whose native values cover >= this share
#   max_fill      fill gaps of up to this many grid steps by interpolation
#                 (flagged in `filled`; bouts keep a count in `n_filled`)
#   ids           NULL = every bird with fine-enough data
quail_grids <- list(
  odba_30min = list(
    grid_min = 30,
    bout_h = 24,
    min_coverage = 0.8,
    max_fill = 2,
    ids = NULL
  ), # 48 values per bout
  odba_10min = list(
    grid_min = 10,
    bout_h = 6,
    min_coverage = 0.8,
    max_fill = 2,
    ids = NULL
  ), # 36 values per bout
  odba_1min = list(
    grid_min = 1,
    bout_h = 1,
    min_coverage = 1,
    max_fill = 2,
    ids = NULL
  ) # 60 values per bout
)
BOUT_TZ <- "Etc/GMT-10" # bouts aligned to AEST (UTC+10) all year: no daylight-saving days of 23/25 h

# putative incubation (from the ODBA, stubble_quail chat, Nov 2026); a check
# for the label-free results, not a label
incubation <- tibble(
  id = "1554",
  from = as.Date("2026-10-08"),
  to = as.Date("2026-10-14")
)

# ── 1. load ──────────────────────────────────────────────────────────────────
odba <- readRDS(here("00_raw_data/quail/odba_native.rds"))
glimpse(odba)
# id, uuid, time (UTC), time_local, odba (Druid units), model (ULTRA 5G P1/C3),
# epoch_min (native epoch, min), lon/lat (nearest GPS fix), solar_hour,
# sun_alt, moon_*, is_night, night_of

# epochs per bird through time
odba |>
  count(id, epoch_min) |>
  pivot_wider(names_from = epoch_min, values_from = n, names_prefix = "min_")

p_epochs <- odba |>
  filter(!is.na(epoch_min)) |>
  ggplot(aes(time_local, id, colour = factor(epoch_min))) +
  geom_point(shape = "|", size = 4) +
  scale_colour_manual(values = PAL_OI, name = "Epoch (min)") +
  labs(x = NULL, y = NULL, title = "ODBA sampling interval through time") +
  theme_bw()
p_epochs
ggsave(file.path(plot_dir, "epochs.png"), p_epochs, width = 10, height = 4)

# ── 2. grids -> bouts ────────────────────────────────────────────────────────
quail_tsbl <- imap(quail_grids, \(s, nm) {
  message("\n", nm, ":")
  odba |>
    odba_to_grid(
      s$grid_min,
      min_coverage = s$min_coverage,
      max_fill = s$max_fill,
      ids = s$ids
    ) |>
    grid_to_bouts(s$grid_min, s$bout_h, bout_tz = BOUT_TZ) |>
    add_diel(s$bout_h) |>
    left_join(incubation, by = "id") |>
    mutate(
      putative_incubation = !is.na(from) & date >= from & date <= to,
      grid_min = s$grid_min
    ) |>
    select(-from, -to)
})

# ── 3. checks + explore ──────────────────────────────────────────────────────
iwalk(quail_tsbl, \(x, nm) {
  cat("\n", nm, "\n")
  print(any(has_gaps(x)$.gaps)) # should be FALSE: complete bouts on a regular grid
  print(
    x |>
      as_tibble() |>
      distinct(id, bout, diel) |>
      count(id, diel) |>
      pivot_wider(names_from = diel, values_from = n, values_fill = 0)
  )
})

iwalk(quail_tsbl, \(x, nm) {
  p <- plot_bout_counts(x, label_col = "diel")
  ggsave(
    file.path(plot_dir, paste0("bouts_per_id_", nm, ".png")),
    p,
    width = 7,
    height = 5
  )
})

# signals: time mode uses the real clock
plot_signal(quail_tsbl$odba_30min, odba, mode = "time", id = "1554")
plot_signal(quail_tsbl$odba_10min, odba, mode = "time", id = "1556")
plot_signal(quail_tsbl$odba_1min, odba, mode = "time", id = "1554")
# 1-min bouts arranged day / twilight / night
plot_signal(
  quail_tsbl$odba_1min,
  odba,
  mode = "behaviours",
  id = "1554",
  label_col = "diel",
  bouts_per_block = 20,
  fs = 1 / 60
)
# putative incubation days against the rest (day bouts)
plot_signal(
  quail_tsbl$odba_30min,
  odba,
  mode = "time",
  id = "1554",
  shade_by = "putative_incubation"
)

# ── 4. save ──────────────────────────────────────────────────────────────────
iwalk(quail_tsbl, \(x, nm) save_tidy(x, paste0("quail_", nm, "_tsbl")))
