# Unsupervised ML for animal activity recognition (PhD Chapter 2)

An R toolkit for unsupervised and label-efficient behaviour recognition from
biologging sensor data: tidy multivariate tsibbles, interactive signal plots,
a library of published feature sets, feature screening, and 2-D projections.
Tested on labelled vulture (Vaadia et al. 2025) and cat (Dunford et al.)
accelerometry, and on stubble quail ODBA from Druid tags.

## Structure

| Folder | Contents |
|---|---|
| `00_raw_data/` | Raw data, never edited. `quail/` holds a snapshot of `odba_native.rds` from the stubble_quail project (see `quail/SOURCE.md`) |
| `01_tidy_data/` | Tidy tsibbles (`<dataset>_tsbl.rds`), features (`features_<dataset>.rds`), screens (`screen_<dataset>_<norm>.rds`), pipeline runs (`pipeline_<dataset>_<run>.rds`) |
| `02_r_scripts/` | Numbered analysis scripts; `R/` holds functions only |
| `03_plots/<script>/` | Figures and tables, one subfolder per script (`screen/`, `screen2/` = earlier runs) |
| `04_reports/`, `99_other/` | Reports; anything else |

## Workflow

- Every script starts with `source(here::here("02_r_scripts/00_setup.R"))`, which loads the core packages, every function in `02_r_scripts/R/`, and constants (`SEED`, `PAL_OI`).
- Scripts run in numbered order. Each reads the previous stage's saved output (`read_tidy()`) and saves its own (`save_tidy()`, `out_dir()`), so any stage can be rerun on its own.
- Tidy data and features are saved as `.rds`: it keeps the tsibble structure and the `feature_info` attribute (which feature sets each column belongs to), which CSV would lose.

| Script | Does | Makes |
|---|---|---|
| `00_init_project.R` | One-off setup (renv, folders, git); not part of the analysis | |
| `00_setup.R` | Shared setup, sourced by every script | |
| `01_import_vultures.R` | Vulture bouts -> tsibble (20 Hz, 5 s bouts) | `vultures_tsbl` |
| `02_import_cats.R` | Continuous cat data -> labelled and unlabelled 2 s bouts (40 Hz) | `cats_tsbl`, `cats_unlab_tsbl` |
| `02b_import_turtles.R` | Green turtles (Jeantet et al. 2020, BEBE formatted; read from outside the project) -> unlabelled 2 s windows (20 Hz), 13 turtles | `turtles_tsbl`, `turtles_lab_tsbl` (same windows + labels, for plotting); not in git |
| `03_import_quail.R` | Quail ODBA -> regular grids cut into clock-aligned bouts | `quail_odba_{30min,10min,1min}_tsbl` |
| `04_features.R` | `calc_features()` for every dataset; DBA window sensitivity | `features_<dataset>` |
| `05_projection.R` | `project_features()` / `explore_features()` | (exploration) |
| `06_screen.R` | `screen_features()`, clusters in the signals, distributions | `screen_<dataset>_<norm>` |
| `07_cluster.R` | The thin pipeline: select, cluster, evaluate, interpret (k-means; vultures, cats and turtles) | `pipeline_<dataset>_<run>` |
| `practice/` | Coding practice and one-off checks: `p01` Flapping and rhythm features; `p02` why MCFS ranks features worse than the Laplacian score (needs both 07 runs) | `03_plots/practice/` |

## Functions (`02_r_scripts/R/`)

| File | Main functions |
|---|---|
| `segment_bouts.R` | `add_segments()`, `make_bouts()` |
| `plot_signal.R` | `plot_signal()` (time / behaviours / individuals modes; `shade_by`, `bouts_per_block`) |
| `calc_features.R` | `calc_features()`, `feature_sets()`, `feature_info()`, `feature_long()`, `cross_feature()` |
| `project_features.R` | `project_features()`, `plot()` method, `projection_params()` |
| `explore_features.R` | `explore_features()` (Shiny) |
| `winlen_sensitivity.R` | `winlen_sensitivity()` |
| `screen_features.R` | `screen_features()`, `plot()` method, `add_clusters()`, `plot_feature_dist()` |
| `choose_k.R` | Label-free rules for the number of clusters: stability, gap statistic, Calinski-Harabasz, Davies-Bouldin, silhouette |
| `cluster_bouts.R` | `select_features()` (stage 3), `cluster_bouts()` (stage 4) |
| `feature_costs.R` | `feature_costs()`, `plot_feature_costs()`: time per window per feature set, and what each feature needs on a tag |
| `evaluate_clusters.R` | `window_labels()`, `evaluate_clusters()`, `rf_ceiling()`, `evaluate_selection()` (stage 5) |
| `summarise_pipeline.R` | `summarise_pipeline()`: the seven questions of "Reading the outputs" in plain sentences |
| `interpret_clusters.R` | `cluster_profiles()`, `plot_profiles()`, `name_clusters()`, `time_budget()` (stage 6) |
| `quail_odba.R` | `odba_to_grid()`, `grid_to_bouts()`, `add_diel()` |
| `utils_project.R` | `out_dir()`, `save_tidy()`, `read_tidy()`, `plot_bout_counts()` |
| `utils_shared.R` | Small helpers used by several files |

## The thin pipeline (`07_cluster.R`)

Six stages, each handing one table to the next. Labels are only read in stage 5.

| Stage | Function | Takes | Gives |
|---|---|---|---|
| 1 Data | scripts 01-03 | raw files | **windows table**: one row per sample, keyed by animal and window (`bout`) |
| 2 Representation | `calc_features()` (04) | windows table | **feature table**: one row per window, one column per feature |
| 3 Select | `select_features()` | feature table | **feature list**: the features kept and why |
| 4 Cluster | `cluster_bouts()` | feature table + list | **assignment table**: the cluster of every window at every K (`k1`, `k2`, ...), plus the K each rule picks |
| 5 Evaluate | `evaluate_clusters()`, `rf_ceiling()` | assignments + labels | **score table**: one row per K |
| 6 Interpret | `cluster_profiles()`, `name_clusters()` | assignments + features | **named behaviours** and time budgets |

What happens, step by step, for one dataset:

1. **Select (stage 3).** Nothing about behaviour is used:
   - *relevance*: every feature is ranked by its Laplacian score, which is
     low when the feature takes similar values in windows that are similar
     overall. Alternative (`relevance = "mcfs"`, needs glmnet): Multi-Cluster
     Feature Selection, which ranks features by how well they describe
     several groupings of the windows at once;
   - *near-copies*: going down that ranking, a feature is skipped if it is a
     near-copy (|Spearman rho| >= 0.9) of one already kept, so of each set of
     copies the most relevant stays;
   - *how many*: the top 3, 5, 10, 20, 40 ... are each clustered, and the
     fewest whose clusters reappear across individuals as well as the best
     are kept (`plot(selected)`);
   - *flag*: features whose variation lies mostly between individuals
     (`id_share` >= 0.5) are flagged, not removed. That can be tag fit or real
     differences between animals; you decide.

   Each selected feature also shows what it would need on a tag (`onboard`,
   see `feature_costs.R`).
2. **Normalise.** Each kept feature is squashed with `RobustSigmoid` (so a
   few extreme windows can't dominate), then z-scaled (so every feature has
   equal say in the distance k-means uses).
3. **Cluster (stage 4).** k-means is fitted for K = 1 to 12. Clusters are
   numbered by size (1 = largest).
4. **Choose K without labels.** Four rules each pick a K:
   - *largest stable*: the largest K whose clusters reproduce across folds of
     individuals;
   - *gap*: the smallest K that clusters clearly better than structureless
     data. This is the only rule that can answer K = 1 ("one behaviour");
   - *Calinski-Harabasz*, *silhouette*: the K with the best ratio of between-
     to within-cluster spread;
   - *Davies-Bouldin*: the K whose clusters overlap their closest neighbour
     least (lowest index).

   `plot(cl, "k")` shows all five.
5. **Evaluate (stage 5).** Only now are the labels joined. For every K:
   - agreement with the labels (ARI, V-measure);
   - macro-F1 after naming each cluster by its majority behaviour. This is
     optimistic: it names clusters with perfect knowledge;
   - how many behaviours are found at all.

   `$rules` shows what each rule's K cost against the best K the labels would
   have chosen. A random forest on the same features, trained on other
   individuals, gives the ceiling. `evaluate_selection()` checks whether the
   label-free choice of how many features landed where the labels would have
   put it.
6. **Interpret (stage 6).** `cluster_profiles()` describes each cluster in
   readable terms: intensity (ODBA), posture (pitch, roll), rhythm (dominant
   frequency), and how far one individual dominates it. With
   `add_clusters()` + `plot_signal()` you look at the raw signal. You then
   name and merge clusters yourself (`name_clusters()`).

### Reading the outputs, in order

Everything for one dataset and run is in `03_plots/07_cluster/<dataset>/<run>/`,
where `<run>` is `RUN_NAME` in `07_cluster.R` (by default the relevance
method, e.g. `laplacian` or `mcfs`), so runs with different settings sit side
by side instead of overwriting each other. **Start with `summary.txt`**: it
answers the seven questions below in plain sentences
(`summarise_pipeline(read_tidy("pipeline_<dataset>_<run>"))` prints it again,
or for another K). Then open the files for the questions you want to look at more
closely; each step answers one question.

| # | Question | Look at | What to look for |
|---|---|---|---|
| 1 | Which features were used, and why? | `feature_ranking.csv` | `status` = selected / near_copy (of `copy_of`) / beyond_n; `id_share` flags; `onboard` cost class |
| 2 | How many features? | `n_features.png` | Top panel (no labels) chose n; bottom panel (labels) checks it |
| 3 | How many clusters (K) does each rule suggest? | `k_rules.png` | Orange points; do the rules agree? |
| 4 | How good was each choice of K? | `scores_by_k.png`, `rules.csv` | `ari_cost` = what each rule lost against the best K; dashed line = supervised ceiling |
| 5 | Which behaviours end up together? | `confusion_k<K>.png`, `recall_k<K>.png` | Rows spread over several clusters = split; one cluster holding several rows = merged |
| 6 | What does each cluster look like? | `profiles_k<K>.png` | Intensity (ODBA, sd), posture (pitch, roll), rhythm (freq); top id share |
| 7 | Do the clusters make sense in the raw signal? | R: `add_clusters()` + `plot_signal()` | Look at a few windows per cluster, then `name_clusters()` |

K in the file names is the default K: the largest K any rule picked
(over-cluster, then name). `rules_all_<run>.csv` (two levels up) puts every
dataset side by side. Feature costs are in `03_plots/04_features/costs_*`.

ARI appears in two roles. *Stability* is an ARI between two clusterings of
held-out animals (no labels). Columns called `ari` compare clusters with the
labels.

Label-free warning signs, per K, in `cl$k_table`:

- `id_dependence`: clusters that track individuals rather than behaviour.
- `min_size`: tiny clusters.
- With continuous windows (cats), `persistence`: share of consecutive
  windows that stay in their cluster, against chance.

## Quail ODBA

ODBA is computed on the tag over each epoch (1-60 min, varying with tag model,
battery and settings), so each value is already a summary. `03_import_quail.R`
averages the native values onto three regular grids (only epochs no longer
than the grid step; gaps of up to 2 steps interpolated and flagged in
`filled`), then cuts each grid into complete bouts aligned to AEST (UTC+10,
no daylight saving): 30-min grid in day bouts (all birds), 10-min grid in 6-h
bouts (birds with 10-min or finer epochs), 1-min grid in 1-h bouts (1554).
Grid, bout length, coverage and gap filling are set in `quail_grids` at the
top of the script. Only the per-stream feature sets apply (`stats`,
`catch22`, `eikelboom`); the accelerometer sets need raw x/y/z.

To update: copy the latest `01_tidy_data/01_tracks/odba_native.rds` from
stubble_quail into `00_raw_data/quail/`, update `SOURCE.md`, rerun 03 onwards.

## First-time setup

Open the project, run `renv::restore()`, then any script.
