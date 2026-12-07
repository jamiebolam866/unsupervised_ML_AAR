# utils_shared.R ---------------------------------------------------------------
# Small helpers used by several of the files in R/. Defined once here so they
# can't drift apart.

# NULL-default: `a %||% b` is `b` when `a` is NULL (base R has this from 4.4).
`%||%` <- function(a, b) if (is.null(a)) b else a

# Direction-free separability of two samples: max(AUC, 1 - AUC), where
# AUC = P(a > b) via the rank-sum (Mann-Whitney U) identity. 0.5 = no
# separation, 1 = perfect. NAs dropped; NA if either sample is empty.
# Used by winlen_sensitivity() and screen_features().
.separability <- function(a, b) {
  a <- a[!is.na(a)]; b <- b[!is.na(b)]
  if (!length(a) || !length(b)) return(NA_real_)
  r  <- rank(c(a, b))
  n1 <- length(a); n2 <- length(b)
  auc <- (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
  max(auc, 1 - auc)
}

# Normalise feature columns for clustering, the same way everywhere:
# normaliseR::normalise() per column (`norm_method`), non-finite -> column
# median, then (optional) z-scaling so every column has equal weight in
# Euclidean k-means. Used by screen_features() and cluster_bouts().
.norm_features <- function(X, norm_method = "RobustSigmoid", scale_cols = TRUE) {
  Xn <- apply(X, 2, function(v) {
    z <- normaliseR::normalise(as.numeric(v), norm_method = norm_method)
    z[!is.finite(z)] <- NA
    z[is.na(z)] <- stats::median(z, na.rm = TRUE)
    z
  })
  if (!is.matrix(Xn)) Xn <- matrix(Xn, ncol = ncol(X), dimnames = list(NULL, colnames(X)))
  Xn[!is.finite(Xn)] <- 0
  if (scale_cols) {
    Xn <- scale(Xn)
    Xn[!is.finite(Xn)] <- 0
    attr(Xn, "scaled:center") <- NULL
    attr(Xn, "scaled:scale") <- NULL
  }
  Xn
}
