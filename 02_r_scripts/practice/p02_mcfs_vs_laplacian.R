# p02_mcfs_vs_laplacian.R — why MCFS ranked features worse than the Laplacian
# score on the vultures (7 Dec 2026)
#
# QUESTION: MCFS (Cai et al. 2010) was one of the best unsupervised feature
# selection methods in the review of Solorio-Fernandez et al. (2020). On our
# data it did worse than the Laplacian score. Why?
#
# SHORT ANSWER (for the methods/discussion): MCFS describes the main
# groupings of the bouts in the neighbour graph (its eigenvectors), then picks
# features that explain those groupings. On the vultures, those groupings are
# mostly POSTURE subgroups within a behaviour, often from a few birds (kinds
# of Lying, Soaring and Standing), not the behaviours themselves. So MCFS
# ranks slow posture features (trends, means) first, and clustering on them
# agrees less with the behaviour labels.
#
# Needs: both 07_cluster.R runs (RELEVANCE = "laplacian" and "mcfs"), so that
# 01_tidy_data/ holds pipeline_vultures_laplacian.rds and
# pipeline_vultures_mcfs.rds. Also RSpectra and glmnet.
# Out: 03_plots/practice/p02/ (CSVs and one plot). Runs in about a minute.

source(here::here("02_r_scripts/00_setup.R"))
plot_dir <- out_dir("plots", "practice", "p02")

feats <- read_tidy("features_vultures")
lap <- read_tidy("pipeline_vultures_laplacian")
mcfs <- read_tidy("pipeline_vultures_mcfs")

# ── 1. the two rankings side by side ─────────────────────────────────────────
# The 10 most relevant features that are not near-copies, for each method.
top10 <- function(sel) {
  sel$ranking |>
    filter(status %in% c("selected", "beyond_n")) |>
    arrange(relevance_rank) |>
    slice_head(n = 10) |>
    pull(feature) |>
    .short_feature()
}
rankings <- tibble(
  rank = 1:10,
  laplacian = top10(lap$selected),
  mcfs = top10(mcfs$selected)
)
rankings
# Laplacian: intensity first (q_sd, sd, min/max). MCFS: posture and slow
# change first (trend, mean, acf1), plus one rhythm feature (q_acf1).

# ── 2. which ranking clusters closer to the behaviours? ──────────────────────
# sel_check = evaluate_selection(): for the top n features, clusters at every
# K scored against the labels. Mean ARI over K = 2-12, best macro-F1, most
# behaviours found.
label_check <- bind_rows(
  laplacian = lap$sel_check,
  mcfs = mcfs$sel_check,
  .id = "relevance"
) |>
  filter(k >= 2) |>
  summarise(
    ari_mean = mean(ari),
    macro_f1_best = max(macro_f1),
    found_most = max(n_found),
    .by = c(relevance, n)
  )
label_check
# Laplacian is clearly better at 3-10 features (mean ARI about 0.51-0.53 vs
# 0.28-0.43). With 20+ features the two are similar, and MCFS never reaches
# the Laplacian score's best (10 features).

# ── 3. what MCFS "sees": the eigenvectors of the neighbour graph ─────────────
# Rebuild exactly what select_features(relevance = "mcfs") used: the same
# candidate features, normalised, and the graph on one representative per
# near-copy group.
s <- mcfs$selected$settings
use <- mcfs$selected$ranking$feature[mcfs$selected$ranking$status != "unusable"]
X <- as.matrix(feats[use])
X[!is.finite(X)] <- NA
Xn <- .norm_features(X, s$norm_method, scale_cols = FALSE)
red <- .redundancy_groups(
  X,
  s$cor_threshold,
  prefer = c(
    "stat",
    "pair",
    "orient",
    "dba",
    "vec",
    "seq",
    "freq",
    "wavelet",
    "custom",
    "catch22"
  )
)
g <- .knn_graph(Xn[, red$feature[red$is_representative]], k = s$laplacian_k)

# The eigenvectors, as in .mcfs_score() (screen_features.R). Each one gives
# every bout a value; bouts at the extremes (largest |value|) are the group
# that eigenvector picks out.
dh <- 1 / sqrt(g$deg)
S <- Matrix::sparseMatrix(
  i = c(g$i, g$j),
  j = c(g$j, g$i),
  x = rep(g$w * dh[g$i] * dh[g$j], 2),
  dims = c(g$n, g$n)
)
e <- RSpectra::eigs_sym(S, k = s$mcfs_k + 1, which = "LA")
Y <- e$vectors[, order(-e$values)][, -1] * dh # drop the trivial (constant) one

# Is the graph in one piece? The number of eigenvalues equal to 1 is the
# number of separate pieces. Several pieces would make eigenvectors that just
# flag small islands of bouts; here only the first is 1, so the graph is whole.
round(sort(e$values, decreasing = TRUE), 4)

# For each eigenvector: the 100 most extreme bouts - which behaviours and
# which birds are they? And which feature does the lasso pick first for it?
Z <- scale(Xn)
Z[!is.finite(Z)] <- 0
eig_table <- map(seq_len(ncol(Y)), \(m) {
  top <- order(-abs(Y[, m]))[1:100]
  lab <- sort(table(feats$label[top]), decreasing = TRUE)
  ids <- sort(table(as.character(feats$id[top])), decreasing = TRUE)
  fit <- glmnet::glmnet(Z, Y[, m], alpha = 1, standardize = FALSE)
  B <- as.matrix(fit$beta) # features x lambda steps, largest lambda first
  step <- which(colSums(B != 0) > 0)[1] # first step with any feature in
  first_in <- rownames(B)[B[, step] != 0]
  tibble(
    eigenvector = m,
    main_behaviour = names(lab)[1],
    behaviour_share = as.numeric(lab[1]) / 100,
    main_bird = names(ids)[1],
    bird_share = as.numeric(ids[1]) / 100,
    n_birds = length(ids),
    first_feature = paste(.short_feature(first_in), collapse = ", ")
  )
}) |>
  list_rbind()
eig_table
# Read: each grouping MCFS describes is a subgroup of ONE common behaviour
# (Soaring, Lying, Standing, Eating), never Flapping or Ground. Half of them
# come almost entirely from a single bird (bird_share 0.7-0.99): individual
# posture or tag fit, not behaviour. The features that explain them are
# posture and slow-change features, which is what MCFS then ranks first.
print(eig_table, width = Inf)

# Behaviour mix of the 100 most extreme bouts per eigenvector, as a plot
eig_mix <- map(seq_len(ncol(Y)), \(m) {
  top <- order(-abs(Y[, m]))[1:100]
  tibble(eigenvector = m, label = feats$label[top])
}) |>
  list_rbind() |>
  count(eigenvector, label)
p <- ggplot(eig_mix, aes(factor(eigenvector), n, fill = label)) +
  geom_col() +
  scale_fill_brewer(palette = "Dark2") +
  labs(
    x = "Graph eigenvector (MCFS describes these)",
    y = "Bouts among the 100 most extreme",
    fill = "Behaviour",
    title = "vultures: what each MCFS grouping picks out",
    subtitle = "Each grouping is a subgroup of one common behaviour; none is Flapping or Ground."
  ) +
  theme_bw()
p

# ── save ─────────────────────────────────────────────────────────────────────
write_csv(rankings, file.path(plot_dir, "top10_rankings.csv"))
write_csv(label_check, file.path(plot_dir, "label_check_by_n.csv"))
write_csv(eig_table, file.path(plot_dir, "mcfs_eigenvectors.csv"))
ggsave(file.path(plot_dir, "mcfs_eigenvectors.png"), p, width = 7, height = 4.5)
