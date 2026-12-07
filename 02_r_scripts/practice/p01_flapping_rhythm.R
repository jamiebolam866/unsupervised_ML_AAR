# p01_flapping_rhythm.R — coding practice 1 (7 Dec 2026)
#
# QUESTION: on the vultures, the pipeline chose 3 features (q_sd, acc_y min,
# acc_x sd) and k-means never gave Flapping a cluster of its own. Does adding
# ONE rhythm feature fix that? And what does it cost in stability?
#
# This time we use our own toolkit (cluster_bouts + evaluate_clusters), not
# k-means by hand, so the answer comes out the same way as in 07_cluster.R.
#
# How to work: run each step, fill in the ___ blanks, and before every
# "PREDICT" line write down what you expect. Ask Claude when stuck.

source(here::here("02_r_scripts/00_setup.R"))

# ── step 1: load what we need (done for you) ─────────────────────────────────
feats <- read_tidy("features_vultures") # one row per 5 s bout, has `label`
res <- read_tidy("pipeline_vultures_laplacian") # 07_cluster.R run with RUN_NAME "laplacian"
chosen <- res$selected$selected$feature # the 3 features it chose
chosen

# ── step 2: find the rhythm features' column names ───────────────────────────
# We want Webb's verthoriz_sd and the lag-1 autocorrelation of the vector
# magnitude (q_acf1). Hint: grep(pattern, names(feats), value = TRUE)
vsd <- grep("verthoriz_sd", names(feats), value = TRUE)
qacf1 <- grep("q_acf1", names(feats), value = TRUE)

# ── step 3: a named list of feature sets to compare ──────────────────────────
# Three sets: the chosen 3; chosen + verthoriz_sd; chosen + q_acf1.
# Hint: list(name = c(...), ...). Names with + or spaces need `backticks`.
sets <- list(
  chosen3 = chosen,
  chosen_vsd = c(chosen, vsd),
  chosen_qacf1 = c(chosen, qacf1)
)

# ── step 4: run ONE set by hand ──────────────────────────────────────────────
# cluster_bouts(data, features, k = ..., seed = SEED) clusters at every K.
# evaluate_clusters(cl) scores the clusters against the labels in `feats`.
# PREDICT: at which K (if any) will Flapping get its own cluster?
# For chosen3, I predict it will not get a cluster
# for vsd, I predict at k=11
# for qacf1, I predict at k=12
cl <- cluster_bouts(feats, sets$chosen3, k = 2:12, seed = SEED, verbose = FALSE)
ev <- evaluate_clusters(cl, dataset = "vultures")
ev # what's in it?

# Where are Flapping's recall and the stability per K? Find them:
# names(ev); names(cl); then filter() the right table.
names(ev)
names(cl)
head(ev$recall)
glimpse(ev$scores)

flap_ev <- ev$recall %>%
  filter(label == "Flapping") %>%
  select(k, flap_recall = recall) # rename for clarity
# add ev$scores stability per k to it by joining on k, then select only the columns we want
flap_ev <- flap_ev %>%
  left_join(ev$scores, by = "k") %>%
  select(k, flap_recall, stability, n_found)

# ── step 5: turn step 4 into a function ──────────────────────────────────────
# Input: a vector of feature names. Output: one tibble with columns
# k, flap_recall, stability, n_found (behaviours found out of 6).
# Hint: ev$scores already has k, stability and n_found; join the Flapping
# rows of ev$recall onto it.
test_set <- function(cols, data, dataset, behaviour) {
  cl <- cluster_bouts(
    data,
    cols,
    k = 2:12,
    seed = SEED,
    verbose = FALSE
  )
  ev <- evaluate_clusters(cl, dataset = dataset)
  lab_ev <- ev$recall %>%
    filter(label == behaviour) %>%
    select(k, recall = recall) %>% # rename for clarity
    # add ev$scores stability per k to it by joining on k, then select only the columns we want
    left_join(ev$scores, by = "k") %>%
    select(k, recall, stability, n_found)

  list(summary = lab_ev, ev = ev, cl = cl)
}
test_c3_vsd$summary

test_c3 <- test_set(sets$chosen3, feats, "vultures", "Flapping") # check it before looping
test_c3_vsd <- test_set(sets$chosen_vsd, feats, "vultures", "Flapping")

# check out Flapping cluster in raw signal, to check it looks like wingbeats
# confirm ids which have Flapping in them and how much flapping
# feats already has one row per bout so is ideal for this
feats |> filter(label == "Flapping") |> count(id, sort = TRUE)
# count(id) is shorthand for group_by(id) |> summarise(n = n()).
#  To stay with the tsibble instead, you'd need distinct(id, bout) first,
#  so each bout counts once.

# Stretch, if you want it: show each bird's flapping as a share of all its bouts.
#  Hint: count(id, label), then mutate(share = n / sum(n), .by = id),
#  then filter to Flapping.
feats |>
  count(id, label) |>
  mutate(share = n / sum(n), .by = id) |>
  filter(label == "Flapping") |>
  arrange(desc(share))

vult_k11 <- add_clusters(read_tidy("vultures_tsbl"), test_c3_vsd$cl, k = 11)

plot_signal(
  vult_k11,
  c(acc_x, acc_y, acc_z),
  mode = "behaviours",
  id = "202378",
  shade_by = names(vult_k11)[ncol(vult_k11)], # the cluster column just added
  fs = 20
)

# 3. A scientific check worth adding.
# You want the Flapping cluster to collect flapping from many birds,
#  not from one bird's tag.
# Your clustering keeps id and label alongside the cluster columns:
test_c3_vsd$cl$assignments |>
  filter(label == "Flapping") |>
  count(id, k11) |> # which column holds the K = 11 clusters? check names()
  print(n = Inf)
# Flapping predominantly is in cluster 10, a few in cluster 7

# ── step 6: run every set ────────────────────────────────────────────────────
# Hint: purrr::imap() gives the function each element AND its name;
# list_rbind() stacks the results. Add a `set` column with the name.
# (about 20 s per set)
out <- imap(sets, \(cols, nm) {
  r <- test_set(cols, feats, "vultures", "Flapping")
  r$summary |> mutate(set = nm) # whatever you named the summary in your list
}) |>
  list_rbind()
# ── step 7: look at it ───────────────────────────────────────────────────────
# One plot: K on x, recall on y, one line per set. Then the same for
# stability. Hint: ggplot(out, aes(k, recall, colour = set)) + geom_line()
ggplot(out, aes(k, recall, colour = set)) +
  geom_line() +
  labs(y = "Flapping recall")

# ── step 8: questions to answer in a sentence each ──────────────────────────
# 1. At which K does each set give Flapping its own cluster?
# K = 11 for chosen + verthoriz_sd, K = 12 for chosen + q_acf1, and no K for chosen3

# 2. How much stability does that cost, and would our stability rule pick it?
# Stability falls as K rises for every feature set, including the chosen 3 on their own
# more clusters means more boundaries that can land differently from one bird to the next
# so "0.9 at k=2" is mostly the cost of high K, not of the new feature.
# comparing the sets at the same K in out, the difference is very small!

# would our stability rule pick it?
# No. the largest-stable rule takes the largest K whose stability is within 0.05 of the best.
# gthe best is around 0.8-0.9 at k=2-3, so K=11 at 0,47 is far outside.
# Flapping only appears at a K that no label-free rule would choose,
# This is the major tension we may face in unsupervised clustering.
#  The most stable clusters with minimal features may not capture rare but important behaviors,
# while adding features to capture those behaviors can reduce overall stability
# and lead to less reliable clustering.
# This may also pose a challenge for edge computing, which will want minimal features computed,
# and/or otherwise the features that can pick out the most biologically significant/distinct behaviours
# (probably on an index of activity)

# being able to ID flapping costs significant stability - from 0.9 if k=2
# down to around 0.5 or even less.

# 3. Why does adding a feature that only matters for 2% of bouts change the
#    clusters at all?

# What k-means minimises: k-means places its centers to make total squared distance from each bout to its center as small as possible.
# every feature counts equally after scaling

# verthoriz-sd changes: adds a new directon in which flapping bouts sit far from eveyrthing else, including eating.
# Squared distances to shared "Eating" center thus become larger

# Why only at high K?
# Only 122 flapping bouts, so giving them ther own center cuts the total distance only a little
# at low K, splitting standing (3,488 bouts) or Soaring cuts it much more so k-means spends its clusters there first
# Only once those big splits are used up, around k-11, is isolating flapping the best remaining move

# Why other clusters change too
# every bout gets new coordinate, not just flapping ones, so all distances shift slightly
# this is why ARI and stability at mid K also moves

# in my own sentence:
# Adding a feature that only matters for 2% of bouts changes the clusters because
# it adds a new direction in which flapping becomes very far from the center it would otherwise share with Eating
# (like Eating, where it would otherwise go)
# K-means is influenced by the number of bouts of each behaviour - especially as this is unlabelled
# Since Flapping is rare (2% of bouts), it only gets its own cluster at high K,
# since majority behaviours like Standing and Soaring dominate clustering
# and splitting a bit group reduces the totla distance more because the saving is summed over thousands of bouts.
# Small group = small saving
# Only once those major splits are used up, around k=11, is isolating flapping the best move for k-means

# Does this mean we should consider balancing out the dataset before clustering?
# That could work if one has labelled data, but since we do not, unsure if that is a wise pre-processing move, or has any precedent.

# Claude:
# On balancing: you're right that balancing by behaviour needs labels,
# so it's out. You can still stop the big groups dominating without labels.
#
# Four ways, from simplest:

# 1. Balance by individual. Take the same number of bouts from each bird.
# This needs no labels and is common in biologging.
# It would help here because one bird (202373) supplies most of the Standing bouts.
#  It won't help Flapping directly, since Flapping is rare within every bird too.

# 2. Sample evenly across the feature space, not across the bouts.
# First over-cluster into, say, 50 small clusters.
# Then take a similar number of bouts from each,
#  and run the real clustering on that sample.
# Dense regions like still birds get thinned and sparse regions like flapping
# keep all their bouts. There's precedent outside biologging:
# "density-biased sampling" in data mining (Palmer & Faloutsos 2000)
# "geometric sketching" in single-cell biology (Hie et al. 2019), which was designed to keep rare cell types from being swamped by common ones. That's your problem exactly, with cells instead of bouts.

# I'm citing both from memory, so check them before relying on them.

# 3. Use an algorithm that doesn't favour big groups.
#  k-means implicitly prefers clusters of similar size and spread.
# HDBSCAN looks for dense regions of any size, and a
#  Gaussian mixture allows unequal cluster sizes and spreads.
#  Both are already in your algorithm comparison,
# and rare behaviours would be a good test for them.

# 4. Coarse-to-fine, which is already on your list.
