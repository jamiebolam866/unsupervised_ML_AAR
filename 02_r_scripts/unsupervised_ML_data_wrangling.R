# Mission: unsupervised clustering analyses

# check and set working directory
getwd()

# call renv::restore() to install packages from lockfile
renv::restore()

# set up renv
renv::init()
# install core setup + utility packages
renv::install("tidyverse")
renv::install("here")
renv::install("usethis")
renv::install("pak")
renv::install("devtools")
renv::install("ddauber/r4np")
renv::install("patchwork")
renv::install("tictoc")
renv::install("brooke-watson/BRRR")
renv::install("tsibble")

# machine learning
renv::install("YuHuiDeakin/rabc")
renv::install("theft")
renv::install("theftdlc")

# stats
renv::install("diptest")
renv::install("RANN")

# load packages
library(tidyverse)
library(here)
library(usethis)
library(pak)
library(devtools)
library(r4np)
library(patchwork)
library(tictoc)
library(BRRR)
library(tsibble)

# machine learning
library(rabc)
library(theft)
library(theftdlc)

# stats
library(diptest)
library(RANN)


# save packages to lockfile
renv::snapshot()

# ensure variables don't save between sessions
usethis::use_blank_slate()

# set up folder system using r4np package - if not already
# ensure r4np is loaded before running the below code (hashed out)
# r4np::create_project_folder()

# set up git
# usethis::use_git()
# usethis::use_github() # use this code to create GitHub repo, but I already did this before manually

# load helper functions
# source("02_r_scripts/utils.R")
source("02_r_scripts/utils_2.R") # new versions to accomodate expanded feature sets

# ensure variables don't save between sessions
usethis::use_blank_slate()

# section 1: load raw ACC data and format for analysis -----
## vulture example - Vaadia et al 2025
# this data is already formatted into segments.
# we want to reformat it into a tsibble,
# common format so we can easily do all subsequent analyses

# load data
## Vultures training dataset Vaadia et al 2025 ------------
vultures <- vroom::vroom(here("00_raw_data/vulture_training_dataset.csv"))

# explore data
glimpse(vultures)
head(vultures)
n_distinct(vultures$device_id)

# data structure:
# bout id - each unique segment
# device id - individual id
# harness - device attachment style
# observed_beh - labelled behaviour
# acc_x - rows 1:100, for a given segment. Sampling at 20Hz, segment 5s long
# acc_y - same as above
# acc_z - same as above
# then made their own features based on these acc measurements -
# can be another feature set for us

# time is not explicit in this dataset, is assumed.
# We either need a timestamp or an index to assign as our time index for the tsibble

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
    t_in_bout = (sample_in_bout - 1) / fs
  ) |>
  relocate(
    id,
    bout,
    sample_in_bout,
    t_in_bout,
    acc_x,
    acc_y,
    acc_z,
    attachment,
    label
  )

vultures_tsbl <- as_tsibble(
  vultures_long,
  key = c(id, bout),
  index = sample_in_bout
)

# print our tsibble
vultures_tsbl

# check the data is ok
nrow(vultures_tsbl) == nrow(vultures) * 100 # 578,300 expected
any(has_gaps(vultures_tsbl)$.gaps) # should be FALSE
count(vultures, device_id, bout_id) |> filter(n > 1) # should return 0 rows
# if this final check returns rows, bout_id is not unique within a device
# as_tsibble() will then erorr on duplicate key_index pairs, and bout will need to be made unique first
# e.g. with consecutive_id() per device

# if we want seconds within a bout for plotting or spectral work,
# add this in after building the tsibble.
# keep sample_in_bout as the index
# vultures_tsbl <- mutate(vultures_tsbl, t_in_bout = (sample_in_bout - 1) / fs)

# data exploration
n_distinct(vultures_tsbl$id)
# how many bouts per ind?
vultures_tsbl %>%
  as_tibble() %>%
  group_by(id) %>%
  summarise(n_bouts = n_distinct(bout)) %>%
  arrange(desc(n_bouts))

# how many behaviours & bouts per ind?
vultures_tsbl %>%
  as_tibble() %>%
  group_by(id, label) %>%
  summarise(n_bouts = n_distinct(bout)) %>%
  arrange(desc(n_bouts))
# View()

# how many behaviour bouts per ind - showing all behaviours per ind?
vultures_tsbl %>%
  as_tibble() %>%
  group_by(id, label) %>%
  summarise(n_bouts = n_distinct(bout)) %>%
  arrange(desc(n_bouts)) %>%
  pivot_wider(names_from = label, values_from = n_bouts)
# %>%
# View()

# stacked bar chart + total bouts per ind underneath
vulture_bouts <- vultures_tsbl |>
  as_tibble() |>
  distinct(id, bout, label) # one row per bout

id_order_vultures <- vulture_bouts |> count(id, sort = TRUE) |> pull(id) # most bouts first

p_n_vult <- vulture_bouts |>
  count(id, name = "n_bouts") |>
  ggplot(aes(factor(id, id_order_vultures), n_bouts)) +
  geom_col(fill = "grey40") +
  labs(x = NULL, y = "Bouts") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90))

p_prop_vult <- vulture_bouts |>
  count(id, label) |>
  ggplot(aes(factor(id, id_order_vultures), n, fill = label)) +
  geom_col(position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "ID", y = "Share of bouts", fill = "Behaviour") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90))

p_n_vult / p_prop_vult + plot_layout(heights = c(1, 2), guides = "collect")


# vizz data with plot_signal
# 3 functions
# 1) time mode: simple data streams over time, stitched bouts together if so
# 2) behaviour mode: plot all behaviours for a given id
# 3) individuals mode: plot all individuals for a given behaviour
# can specify however many data streams you want!
# Really easy

plot_signal(vultures_tsbl, acc_x, mode = "time", id = "202367", fs = 20)
plot_signal(vultures_tsbl, c(acc_x, acc_y, acc_z), id = "202367", fs = 20)
plot_signal(
  vultures_tsbl,
  c(acc_x, acc_y, acc_z),
  mode = "behaviours",
  id = "202367",
  fs = 20
)
plot_signal(
  vultures_tsbl,
  c(acc_x, acc_y, acc_z),
  mode = "behaviours",
  id = "202378",
  fs = 20
)

plot_signal(
  vultures_tsbl,
  acc_x:acc_z,
  mode = "individuals",
  behaviour = "Standing",
  fs = 20
)
plot_signal(
  vultures_tsbl,
  acc_x:acc_z,
  mode = "individuals",
  behaviour = "Flapping",
  fs = 20
)
plot_signal(
  vultures_tsbl,
  acc_x:acc_z,
  mode = "individuals",
  behaviour = "Soaring",
  fs = 20
)

# specify sensor roles for given sensor axes ---
# which ACC axes correspond to sway, surge and heave?
vulture_sensors <- tibble::tribble(
  ~sensor , ~type           , ~column , ~role   , ~sign ,
  "acc"   , "accelerometer" , "acc_x" , "sway"  ,     1 ,
  "acc"   , "accelerometer" , "acc_y" , "surge" ,     1 ,
  "acc"   , "accelerometer" , "acc_z" , "heave" ,     1
)

# feature calculation -----
tic()
vulture_features <- calc_features(
  vultures_tsbl,
  c(acc_x, acc_y, acc_z),
  feature_set = c(
    "catch22",
    "rabc_time2",
    "rabc_freq",
    "yu_full",
    "yu_reduced",
    "collins",
    "harvey_carroll",
    "arrieta",
    "eikelboom",
    "vaadia"
  ),
  catch24 = TRUE,
  sensors = vulture_sensors,
  winlen_dba_s = 1,
  fs = 20,
  seed = 123
)
toc()
# 15 seconds for all feature sets
BRRR::skrrrahh("soulja")

vulture_features |> project_features(feature_set = "collins") |> plot()

projection_params("UMAP") # table of settings, defaults, allowed ranges and what each does

project_features(
  vulture_features,
  norm_method = "RobustSigmoid",
  low_dim_method = "UMAP",
  params = list(n_neighbors = 50, min_dist = 0.02)
) |>
  plot(colour_by = "label")

tic()
vf_red <- calc_features(
  vultures_tsbl,
  c(acc_x, acc_y, acc_z),
  feature_set = c(
    "yu_reduced"
  ),
  catch24 = FALSE,
  sensors = vulture_sensors,
  winlen_dba_s = 1,
  fs = 20,
  seed = 123
)
toc()

# use feature_sets with a given feature set to check what features it includes
feature_sets("eikelboom") # what a set contains
feature_sets("catch22") # what a set contains
feature_sets("yu_full") # what a set contains
feature_sets("yu_reduced") # what a set contains
feature_sets("rabc_time2") # what a set contains
feature_sets("harvey_carroll") # what a set contains
feature_sets("vaadia") # what a set contains

# tic()
# vulture_features <- calc_features(
#   vultures_tsbl,
#   c(acc_x, acc_y, acc_z),
#   feature_set = c("catch22", "rabc_time2", "rabc_freq"),
#   winlen_dba_s = 1, # same as original winlen_dba = 21
#   fs = 20,
#   catch24 = TRUE
# )
# toc()
# BRRR::skrrrahh("soulja")

# calc_features(
#   vultures_tsbl,
#   c(acc_x, acc_y, acc_z),
#   feature_set = c("catch22", "rabc_time2", "rabc_freq"),
#   winlen_dba_s = 1,
#   fs = 20
# )
# calc_features(
#   vultures_tsbl,
#   acc_x,
#   feature_set = "catch22",
#   features = list(mean = mean, sd = sd)
# )
# calc_features(
#   vultures_tsbl,
#   c(acc_x, acc_y, acc_z),
#   feature_set = NULL,
#   features = list(mean = mean, sd = sd)
# )
# calc_features(
#   vultures_tsbl,
#   c(acc_x, acc_y, acc_z),
#   feature_set = NULL,
#   features = list(mean = mean, range = \(v) max(v) - min(v))
# )

# calc_features(
#   vultures_tsbl,
#   c(acc_x, acc_y, acc_z),
#   feature_set = NULL,
#   winlen_dba_s = 1,
#   fs = 20,
#   features = list(
#     mean = mean,
#     odba = cross_feature(
#       c("acc_x", "acc_y", "acc_z"),
#       function(x, y, z, winlen) {
#         sba <- function(v) roll_static(v, winlen)
#         mean(
#           abs(x - sba(x)) + abs(y - sba(y)) + abs(z - sba(z)),
#           na.rm = TRUE
#         )
#       },
#       window = TRUE
#     )
#   )
# )

tic()
v2 <- calc_features(
  vultures_tsbl,
  c(acc_x, acc_y, acc_z),
  # feature_set = c("catch22", "rabc_time2", "rabc_freq"),
  feature_set = c(
    "catch22",
    "rabc_time2",
    "rabc_freq",
    "yu_full",
    "yu_reduced",
    "collins",
    "harvey_carroll",
    "arrieta",
    "eikelboom",
    "vaadia"
  ),
  features = list(
    mean = mean,
    odba = cross_feature(
      c("acc_x", "acc_y", "acc_z"),
      function(x, y, z, winlen) {
        sba <- function(v) roll_static(v, winlen)
        mean(
          abs(x - sba(x)) + abs(y - sba(y)) + abs(z - sba(z)),
          na.rm = TRUE
        )
      },
      window = TRUE
    )
  ),
  winlen_dba_s = 1, # same as original winlen_dba = 21
  fs = 20,
  catch24 = TRUE,
  sensors = vulture_sensors,
  seed = 123
)
toc()
BRRR::skrrrahh("liljon")

v_freq <- calc_features(
  vultures_tsbl,
  c(acc_x, acc_y, acc_z),
  feature_set = c("rabc_freq"),
  winlen_dba_s = 1, # same as original winlen_dba = 21
  fs = 20
)

glimpse(vulture_features)
head(vulture_features)
# decide whether to set winlen_dba as based on segment sample length (0.05s for vultures)
# or based on seconds.
# for now have gone with seconds, but can change back if needed

# winlen sensitvity - figure out wtf this is doing
# res <- winlen_sensitivity(vultures_tsbl, fs = 20)
res <- winlen_sensitivity(
  vultures_tsbl,
  fs = 20,
  winlen_s = c(0.25, 0.5, 0.75, 1, 1.5, 2, 3),
  ref_s = 1
)
res$overview # one row per window
res$plots$separation # also $odba_by_label, $stability_cost

# plot dimension_reduction ------
#' calc_features(vultures_tsbl, c(acc_x, acc_y, acc_z), feature_set = "catch22") |>
#'   project_features(norm_method = "RobustSigmoid", unit_int = TRUE,
#'                    low_dim_method = "PCA") |>
#'   plot()

v2 %>%
  project_features(
    norm_method = "zScore",
    unit_int = TRUE,
    low_dim_method = "UMAP",
    seed = 12
  ) %>%
  plot()

v2 %>%
  project_features(
    norm_method = "zScore",
    feature_set = "rabc_time2",
    unit_int = TRUE,
    low_dim_method = "UMAP",
    seed = 12
  ) %>%
  plot()

v2 %>%
  project_features(
    norm_method = "zScore",
    feature_set = "rabc_time2",
    unit_int = TRUE,
    low_dim_method = "PCA",
    seed = 12
  ) %>%
  plot()

v2 %>%
  project_features(
    norm_method = "zScore",
    feature_set = "rabc_time2",
    unit_int = TRUE,
    low_dim_method = "tSNE",
    seed = 12
  ) %>%
  plot()

# make object to inspect
v2_proj <- v2 %>%
  project_features(
    norm_method = "zScore",
    feature_set = "rabc_time2",
    unit_int = TRUE,
    low_dim_method = "PCA",
    seed = 12
  )

# plot dimension reduction for a specific behaviour only - e.g. flapping
v2 %>%
  # mutate(label = if_else(label == "Flapping", "Flapping", "Other")) %>%
  project_features(
    norm_method = "zScore",
    feature_set = "rabc_time2",
    unit_int = TRUE,
    low_dim_method = "UMAP",
    seed = 12
  ) %>%
  plot()

v2 %>%
  explore_features()

# import another dataset - cats ----
cats_raw <- vroom::vroom(here(
  "00_raw_data/Dunford_et_al._Cats_calibrated_data.csv"
))
glimpse(cats_raw)

cats <- cats_raw %>%
  select(
    id = ID,
    time = Time,
    acc_x = AccX,
    acc_y = AccY,
    acc_z = AccZ,
    label = Behaviour
  ) %>%
  mutate(id = as.factor(id), attachment = "collar") %>%
  relocate(attachment, .before = label) %>%
  arrange(id, time)

# now need to separate into bouts
# cats |> add_segments(min_gap_s = 5, label_col = "label")
# cats |> make_bouts(min_gap_s = 5, nrow = 100)   # label ignored entirely

cats_tsbl <- cats |>
  add_segments(min_gap_s = 5, label_col = "label") |>
  make_bouts(min_gap_s = 5, duration_s = 2, fs = 40)

# check the data is ok
any(has_gaps(cats_tsbl)$.gaps) # should be FALSE

# data exploration
n_distinct(cats_tsbl$id)

# how many bouts per ind?
cats_tsbl %>%
  as_tibble() %>%
  group_by(id) %>%
  summarise(n_bouts = n_distinct(bout)) %>%
  arrange(desc(n_bouts))

# how many behaviours & bouts per ind?
cats_tsbl %>%
  as_tibble() %>%
  group_by(id, label) %>%
  summarise(n_bouts = n_distinct(bout)) %>%
  arrange(desc(n_bouts))
# View()

# how many behaviour bouts per ind - showing all behaviours per ind?
cats_tsbl %>%
  as_tibble() %>%
  group_by(id, label) %>%
  summarise(n_bouts = n_distinct(bout)) %>%
  arrange(desc(n_bouts)) %>%
  pivot_wider(names_from = label, values_from = n_bouts)
# %>%
# View()

# stacked bar chart + total bouts per ind underneath
cat_bouts <- cats_tsbl |>
  as_tibble() |>
  distinct(id, bout, label) # one row per bout

id_order_cats <- cats_tsbl |> count(id, sort = TRUE) |> pull(id) # most bouts first

p_n_cat <- cat_bouts |>
  count(id, name = "n_bouts") |>
  ggplot(aes(factor(id, id_order_cats), n_bouts)) +
  geom_col(fill = "grey40") +
  labs(x = NULL, y = "Bouts") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90))

p_prop_cat <- cat_bouts |>
  count(id, label) |>
  ggplot(aes(factor(id, id_order_cats), n, fill = label)) +
  geom_col(position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "ID", y = "Share of bouts", fill = "Behaviour") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90))

p_n_cat / p_prop_cat + plot_layout(heights = c(1, 2), guides = "collect")

# visualise and inspect data
plot_signal(
  cats_tsbl,
  c(acc_x, acc_y, acc_z),
  mode = "behaviours",
  id = "M1",
  fs = 40
)

plot_signal(
  cats_tsbl,
  acc_x:acc_z,
  mode = "individuals",
  behaviour = "Trot",
  fs = 40
)

cats_sensors <- tibble::tribble(
  ~sensor , ~type           , ~column , ~role   , ~sign ,
  "acc"   , "accelerometer" , "acc_x" , "sway"  ,     1 ,
  "acc"   , "accelerometer" , "acc_y" , "surge" ,     1 ,
  "acc"   , "accelerometer" , "acc_z" , "heave" ,     1
)

# run workflow on these to check feature calculation and UMAP works
# feature calculation - cats labelled
tic()
cats_lab_features <- calc_features(
  cats_tsbl,
  c(acc_x, acc_y, acc_z),
  feature_set = c(
    "catch22",
    "rabc_time2",
    "rabc_freq",
    "yu_full",
    "yu_reduced",
    "collins",
    "harvey_carroll",
    "arrieta",
    "eikelboom",
    "vaadia"
  ),
  sensors = cats_sensors,
  winlen_dba_s = 1, # 2s segment windows
  fs = 40,
  catch24 = TRUE
)
toc()
BRRR::skrrrahh("soulja")

# check impact of window length for DBA calculations
# winlen sensitvity - figure out wtf this is doing
# res <- winlen_sensitivity(vultures_tsbl, fs = 20)
res_cats <- winlen_sensitivity(
  cats_tsbl,
  fs = 40,
  winlen_s = c(0.25, 0.5, 0.75, 1, 1.25, 1.5, 1.75, 2),
  ref_s = 1
)
res_cats$overview # one row per window
res_cats$plots$separation # also $odba_by_label, $stability_cost

# view features projected
cats_lab_features %>%
  #   mutate(label = if_else(label == "Walk", "Walk", "Other")) %>%
  project_features(
    norm_method = "zScore",
    feature_set = c("catch22", "rabc_time2", "rabc_freq"),
    unit_int = TRUE,
    low_dim_method = "UMAP",
    seed = 12
  ) %>%
  plot()

cats_lab_features %>%
  #   mutate(label = if_else(label == "Walk", "Walk", "Other")) %>%
  project_features(
    norm_method = "zScore",
    feature_set = "rabc_freq",
    unit_int = TRUE,
    low_dim_method = "UMAP",
    seed = 12
  ) %>%
  plot()

# then can go onto clustering or some other thing to test & select features

# trying with cats - unlabelled
# remove label column
cats_unlab <- cats %>% select(-label)

# segment + format data
cats_unlab |>
  add_segments(min_gap_s = 2) # %>% View()

cats_unlab %>%
  make_bouts(min_gap_s = 2, duration_s = 2, fs = 40) # %>% View()

cats_unlab_tsbl <- cats_unlab |>
  add_segments(min_gap_s = 2) |>
  make_bouts(min_gap_s = 2, duration_s = 2, fs = 40)
# seems to be same output with or without add_segments
# confirm with Claude what add_segments actually does then!

# check the data is ok
any(has_gaps(cats_unlab_tsbl)$.gaps) # should be FALSE

# data exploration
n_distinct(cats_unlab_tsbl$id)

# total bouts per ind
cat_unlab_bouts <- cats_unlab_tsbl |>
  as_tibble() |>
  distinct(id, bout) # one row per bout

id_order_cats_unlab <- cats_unlab_tsbl |> count(id, sort = TRUE) |> pull(id) # most bouts first

cat_unlab_bouts |>
  count(id, name = "n_bouts") |>
  ggplot(aes(factor(id, id_order_cats_unlab), n_bouts)) +
  geom_col(fill = "grey40") +
  labs(x = NULL, y = "Bouts") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90))

# visualise signal
plot_signal(cats_unlab_tsbl, acc_x:acc_z, mode = "time", id = "F1", fs = 40)

# feature calculation - cats unlabelled
# tic()
# cats_unlab_features <- calc_features(
#   cats_unlab_tsbl,
#   c(acc_x, acc_y, acc_z),
#   feature_set = c("catch22", "rabc_time2", "rabc_freq"),
#   winlen_dba_s = 1, # 2s segment windows
#   fs = 40,
#   catch24 = TRUE
# )
# toc()
# BRRR::skrrrahh("liljon")

tic()
cats_unlab_features <- calc_features(
  cats_unlab_tsbl,
  c(acc_x, acc_y, acc_z),
  feature_set = c(
    "catch22",
    "rabc_time2",
    "rabc_freq",
    "yu_full",
    "yu_reduced",
    "collins",
    "harvey_carroll",
    "arrieta",
    "eikelboom",
    "vaadia"
  ),
  sensors = cats_sensors,
  winlen_dba_s = 1, # 2s segment windows
  fs = 40,
  catch24 = TRUE
)
toc()
BRRR::skrrrahh("liljon")

# project and try identify patterns
cats_unlab_features %>%
  project_features(
    norm_method = "zScore",
    feature_set = "rabc_freq",
    unit_int = TRUE,
    low_dim_method = "UMAP",
    seed = 12
  ) %>%
  plot()

# cats_unlab_features %>%
#   project_features(
#     norm_method = "zScore",
#     feature_set = "rabc_time",
#     unit_int = TRUE,
#     low_dim_method = "UMAP",
#     seed = 12
#   ) %>%
#   plot()

cats_unlab_features %>%
  project_features(
    norm_method = "zScore",
    feature_set = "rabc_time2",
    unit_int = TRUE,
    low_dim_method = "UMAP",
    seed = 12
  ) %>%
  plot()

cats_unlab_features %>%
  project_features(
    norm_method = "zScore",
    feature_set = "catch22",
    unit_int = TRUE,
    low_dim_method = "UMAP",
    seed = 12
  ) %>%
  plot()

# next step - build shiny app to interactively toggle given features on or off before projecting
# features in shiny app listed based on the feature_set(s) listed in project_features!
# so shiny app feature check buttons will be dependent on what is available in the feature set
vulture_features |>
  explore_features()

v2 %>%
  explore_features()

v_freq %>%
  explore_features()

cats_lab_features %>%
  explore_features()

cats_unlab_features %>%
  explore_features()

# next step - screening features in R, before feature selection -----
# screen_features
# Per-feature screening of a calc_features() output, before feature selection.
# Scores every feature on several complementary criteria, with or without
# behaviour labels, and returns tidy tables you can sort, filter and plot.

# default screen_features uses RobustSigmoid normalisation

tic()
scr_vf <- screen_features(vulture_features) # default K sweep 2–12
scr_vf_red <- screen_features(vf_red, norm_method = "zScore") # default K sweep 2–12
toc()

vult_cl <- add_clusters(vultures_tsbl, scr_vf, k = 5)

# plot_signal with clusters highlighted
plot_signal(
  vult_cl,
  c(acc_x, acc_y, acc_z),
  mode = "individuals",
  behaviour = "Standing",
  shade_by = "cluster_k5",
  #bouts_per_block = 30,
  #  arrange_by_shade = TRUE,
  fs = 20
)

plot_signal(
  vult_cl,
  c(acc_x, acc_y, acc_z),
  mode = "individuals",
  behaviour = "Flapping",
  shade_by = "cluster_k5",
  #bouts_per_block = 30,
  #  arrange_by_shade = TRUE,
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

# 274.37 sec - 5 mins!
scr_vf # summary, incl. the largest stable K
scr_vf$summary # one row per feature, all criteria
plot(scr_vf, "stability") # also "pairs", "redundancy"
plot(scr_vf, "pairs")
plot(scr_vf, "redundancy")
plot(scr_vf, "clusters", k = 2)
plot(scr_vf, "clusters", k = 3)
plot(scr_vf, "clusters", k = 5)
plot(scr_vf, "clusters", k = 6)

# checking dip_stat and multimodality for given features

feats <- c("stat__acc_z__sd", "freq__acc_z__entropy", "stat__acc_y__mean")

vulture_features |>
  dplyr::select(label, dplyr::all_of(feats)) |>
  tidyr::pivot_longer(-label, names_to = "feature") |>
  dplyr::left_join(
    dplyr::select(scr_vf$summary, feature, dip_stat, dip_p),
    by = "feature"
  ) |>
  dplyr::mutate(
    feature = sprintf("%s\ndip = %.3f, p = %.2g", feature, dip_stat, dip_p)
  ) |>
  ggplot(aes(value, fill = label)) +
  geom_histogram(bins = 80) +
  facet_wrap(~feature, scales = "free") +
  theme_bw() +
  scale_x_log10()
# for sd-type features, add + scale_x_log10()

# plot_feature_dist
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

# loads of panels if loads of ids, so also can specify given ids
# one panel per chosen bird, in the order you give
plot_feature_dist(
  vulture_features,
  "stat__acc_y__mean",
  scr = scr_vf,
  by_id = TRUE,
  ids = c("202373", "202385", "3"),
  fill_by = "label"
)

# one bird (or several) pooled into a single distribution, any number of features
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
  dplyr::filter(is_representative, dip_p < 0.01, dip_stat < 0.01) |>
  dplyr::pull(feature)
plot_feature_dist(vulture_features, head(odd, 6), scr = scr_vf)

# we can see standing is largely split into 3 main clusters - how come?
scr_vf$assignments |>
  dplyr::filter(label == "Standing") |>
  dplyr::count(id, k5) |>
  tidyr::pivot_wider(names_from = k5, values_from = n, values_fill = 0)

vultures_tsbl %>%
  dplyr::filter(label == "Standing") %>%
  dplyr::count(id, attachment)

scr_vf$scores

scr_vf$pairs
scr_vf$groups
scr_vf$stability


# To see what the three Standing types are, compare their typical feature values
# (this uses this run’s cluster numbers):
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
st <- scr_vf$assignments |>
  dplyr::filter(label == "Standing", k5 %in% c(1, 3, 4))
st <- dplyr::bind_cols(st, vulture_features[st$.row, feat])
st |>
  dplyr::group_by(k5) |>
  dplyr::summarise(n = dplyr::n(), dplyr::across(dplyr::all_of(feat), median)) # %>% View()

# use plot_signal to view data
k5_scr_vf1 <- scr_vf$assignments |>
  dplyr::mutate(bout = vulture_features$bout[.row]) |>
  dplyr::select(id, bout, cluster_k5 = k5) |>
  dplyr::mutate(cluster_k5 = factor(cluster_k5))
vult_cl_vf1 <- dplyr::left_join(vultures_tsbl, k5_scr_vf1, by = c("id", "bout"))

# "clusters mode": one bird, arranged by cluster instead of behaviour
plot_signal(
  vult_cl_vf1,
  c(acc_x, acc_y, acc_z),
  mode = "behaviours",
  id = "202385",
  label_col = "cluster_k5",
  fs = 20
)

# one cluster, every bird

plot_signal(
  vult_cl_vf1,
  c(acc_x, acc_y, acc_z),
  mode = "individuals",
  behaviour = "2",
  label_col = "cluster_k5",
  fs = 20
)

plot_signal(
  vult_cl_vf1,
  c(acc_x, acc_y, acc_z),
  mode = "individuals",
  behaviour = "4",
  label_col = "cluster_k5",
  fs = 20
)

# Standing only, arranged by cluster (the three Standing types side by side)
plot_signal(
  dplyr::filter(vult_cl_vf1, label == "Standing"),
  c(acc_x, acc_y, acc_z),
  mode = "behaviours",
  id = "202385",
  label_col = "cluster_k5",
  fs = 20
)

#####
#### rerun screen_features with z-score normalisation and see impact
tic()
scr_vf <- screen_features(vulture_features, norm_method = "zScore") # default K sweep 2–12
toc()


scr_vf2 # summary, incl. the largest stable K
scr_vf2$summary # one row per feature, all criteria
plot(scr_vf2, "stability") # also "pairs", "redundancy"
plot(scr_vf2, "pairs")
plot(scr_vf2, "redundancy")
plot(scr_vf2, "clusters", k = 5)

# we can see standing is largely split into 3 main clusters - how come?
scr_vf2$assignments |>
  dplyr::filter(label == "Standing") |>
  dplyr::count(id, k5) |>
  tidyr::pivot_wider(names_from = k5, values_from = n, values_fill = 0)

scr_vf2$scores
scr_vf2$pairs
scr_vf2$groups
scr_vf2$stability

# To see what the three Standing types are, compare their typical feature values
# (this uses this run’s cluster numbers):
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
st <- scr_vf2$assignments |>
  dplyr::filter(label == "Standing", k5 %in% c(1, 4, 5))
st <- dplyr::bind_cols(st, vulture_features[st$.row, feat])
st |>
  dplyr::group_by(k5) |>
  dplyr::summarise(
    n = dplyr::n(),
    dplyr::across(dplyr::all_of(feat), median)
  ) %>%
  View()

# save plots
dir.create("03_plots/screen2", recursive = TRUE, showWarnings = FALSE)
readr::write_csv(scr_vf$summary, "03_plots/screen2/vultures_summary.csv")
readr::write_csv(scr_vf$groups, "03_plots/screen2/vultures_groups.csv")
readr::write_csv(scr_vf$stability, "03_plots/screen2/vultures_stability.csv")
readr::write_csv(scr_vf$pairs, "03_plots/screen2/vultures_pairs.csv")
ggplot2::ggsave(
  "03_plots/screen2/vultures_stability.png",
  plot(scr_vf, "stability"),
  width = 8,
  height = 5
)
ggplot2::ggsave(
  "03_plots/screen2/vultures_pairs.png",
  plot(scr_vf, "pairs"),
  width = 10,
  height = 7
)
ggplot2::ggsave(
  "03_plots/screen2/vultures_redundancy.png",
  plot(scr_vf, "redundancy"),
  width = 8,
  height = 7
)
ggplot2::ggsave(
  "03_plots/screen2/vultures_clusters_k5.png",
  plot(scr_vf, "clusters", k = 5),
  width = 8,
  height = 7
)
