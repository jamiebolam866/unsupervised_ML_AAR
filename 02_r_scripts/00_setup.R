# 00_setup.R — shared setup, sourced at the top of every analysis script:
#   source(here::here("02_r_scripts/00_setup.R"))
# Loads the core packages, every function in 02_r_scripts/R/, and constants.
# Specialist packages (umap, Rtsne, mclust, ...) are called with pkg:: inside
# the functions, so they only need to be installed, not loaded.

suppressPackageStartupMessages({
  library(here)
  library(tidyverse)
  library(tsibble)
  library(patchwork)
  library(tictoc)
  library(BRRR)
})

# project functions: every .R file in 02_r_scripts/R/
list.files(here("02_r_scripts/R"), pattern = "\\.R$", full.names = TRUE) |>
  walk(source)

# ── constants ────────────────────────────────────────────────────────────────
SEED <- 123
TIDY_DIR <- here("01_tidy_data")

# Okabe-Ito (colourblind-safe)
PAL_OI <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
            "#0072B2", "#D55E00", "#CC79A7", "#000000")

options(dplyr.summarise.inform = FALSE)
