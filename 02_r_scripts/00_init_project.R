# 00_init_project.R — run ONCE, line by line, when (re)creating the project.
# Not part of the analysis. Open the project in Positron/RStudio first so the
# working directory is the project root.

# 1. renv: project-specific package library + lockfile -----------------------
# On a new machine, this is all you need:
renv::restore()

# Already done when the project was created (kept for the record):
# renv::init()
# renv::install(c(
#   "tidyverse", "here", "usethis", "pak", "devtools", "ddauber/r4np",
#   "patchwork", "tictoc", "brooke-watson/BRRR", "tsibble"
# ))
# # machine learning
# renv::install(c("YuHuiDeakin/rabc", "theft", "theftdlc", "ranger", "glmnet", "RSpectra"))
# # stats
# renv::install(c("diptest", "RANN"))
# renv::snapshot()

# 2. Folders (r4np layout: 00_raw_data, 01_tidy_data, 02_r_scripts, ...) ---------
# r4np::create_project_folder()

# 3. Git + GitHub ---------------------------------------------------------------
usethis::use_blank_slate() # never save/restore .RData between sessions
# usethis::use_git()
# usethis::use_github() # repo was created manually
