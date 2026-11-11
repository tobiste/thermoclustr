# Adjusted Rand index of two partitions (Hubert & Arabie, 1985)
adjusted_rand_index <- function(a, b) {
  tab <- table(a, b)
  n <- sum(tab)
  sum_ij <- sum(choose(tab, 2))
  sum_a <- sum(choose(rowSums(tab), 2))
  sum_b <- sum(choose(colSums(tab), 2))
  expected <- sum_a * sum_b / choose(n, 2)
  maximum <- (sum_a + sum_b) / 2
  if (isTRUE(all.equal(maximum, expected))) return(1)
  (sum_ij - expected) / (maximum - expected)
}

# Jaccard similarity of each cluster in `ref` to its best match in `new`
cluster_jaccard <- function(ref, new) {
  vapply(split(seq_along(ref), ref), function(i) {
    max(vapply(split(seq_along(new), new), function(j) length(intersect(i, j)) / length(union(i, j)), numeric(1)))
  }, numeric(1))
}

#' Stability of path clusters under subsampling
#'
#' Assesses how reproducible a clustering is. The paths are clustered once
#' (reference clustering). Then, repeatedly, a random subset of the paths is
#' drawn, re-clustered with the same method and number of clusters, and compared
#' to the reference clustering of the same paths. Two agreement measures are
#' reported: the adjusted Rand index (ARI; 1 = identical partitions, around 0 =
#' agreement expected by chance) and the Jaccard similarity of every reference
#' cluster to its best-matching new cluster. Stable clusters are re-found
#' (Jaccard values close to 1) in most subsamples. A common rule of thumb is that
#' mean Jaccard values above about 0.75 indicate a stable, and below about 0.6 an
#' unreliable cluster (Hennig, 2007).
#'
#' The function can be used to (i) compare different numbers of clusters `k`
#' (choose the largest `k` whose clusters are still stable, in addition to the
#' average silhouette width, see [path_nbclust()]), and (ii) to test how many
#' paths are needed: with several values for `frac`, a decrease of stability with
#' a smaller number of paths indicates that the clustering depends on the
#' sample size. Note that subsampling a single set of paths cannot detect
#' structure that is caused by the sampling algorithm of the inverse model
#' itself; for that, compare clusterings from independent model runs.
#'
#' @param x object of class `"tTdiss"` (output of [path_diss()]).
#' @param k integer vector. Numbers of clusters to test.
#' @param method character. A clustering method of [cluster_paths()] that takes
#' the number of clusters as argument (`"hclust"`, `"pam"`, `"kmeans"`,
#' `"diana"`, `"agnes"`, `"clara"`, `"specc"`, `"fanny"`).
#' @param B integer. Number of subsamples per combination of `k` and `frac`.
#' @param frac numeric vector between 0 and 1. Fraction(s) of the paths drawn
#' (without replacement) in each subsample.
#' @param seed optional integer, passed to [set.seed()].
#' @param ... further arguments passed to [cluster_paths()].
#'
#' @returns a list with the class `"tTstability"`:
#' \describe{
#' \item{`summary`}{`data.frame` with, for each `k` and `frac`, the mean and
#' standard deviation of the ARI (`ari_mean`, `ari_sd`), the mean over
#' subsamples of the mean Jaccard value of the clusters (`jaccard_mean`), and of
#' their minimum, i.e. the least stable cluster (`jaccard_min`)}
#' \item{`replicates`}{`data.frame` with the results of every subsample}
#' }
#'
#' @references Hennig, C., 2007, Cluster-wise assessment of cluster stability:
#' Computational Statistics & Data Analysis, v. 52, p. 258-271.
#'
#' @export
#'
#' @examples
#' \donttest{
#' data(tT_paths)
#' pd <- path_diss(subset(tT_paths$paths, Comp_GOF >= 0.4))
#' cluster_stability(pd, k = 2:4, B = 20, seed = 1)$summary
#' }
cluster_stability <- function(x, k = 2:6, method = "pam", B = 100L, frac = 0.8, seed = NULL, ...) {
  stopifnot(inherits(x, "tTdiss"))
  method <- match.arg(method, c("hclust", "pam", "kmeans", "diana", "agnes", "clara", "specc", "fanny"))
  stopifnot(all(frac > 0 & frac < 1), B >= 1, all(k >= 2))
  if (!is.null(seed)) set.seed(seed)
  
  dm <- as.matrix(x$diss)
  n <- nrow(dm)
  stopifnot(max(k) < floor(min(frac) * n))
  
  rows <- list()
  for (kk in k) {
    ref <- as.integer(as.character(cluster_paths(x, k = kk, method = method, warn = FALSE, ...)$cluster))
    for (ff in frac) {
      m <- max(kk + 1L, round(ff * n))
      for (b in seq_len(B)) {
        i <- sort(sample.int(n, m))
        sub <- list(
          paths = x$paths[i, ],
          diss = stats::as.dist(dm[i, i]),
          dist = x$dist
        )
        class(sub) <- c("list", "tTdiss")
        new <- as.integer(as.character(cluster_paths(sub, k = kk, method = method, warn = FALSE, ...)$cluster))
        jac <- cluster_jaccard(ref[i], new)
        rows[[length(rows) + 1L]] <- data.frame(
          k = kk, frac = ff, b = b,
          ari = adjusted_rand_index(ref[i], new),
          jaccard_mean = mean(jac), jaccard_min = min(jac)
        )
      }
    }
  }
  rep <- do.call(rbind, rows)
  
  agg <- stats::aggregate(cbind(ari, jaccard_mean, jaccard_min) ~ k + frac, data = rep, FUN = mean)
  agg_sd <- stats::aggregate(ari ~ k + frac, data = rep, FUN = stats::sd)
  names(agg_sd)[3] <- "ari_sd"
  smry <- merge(agg, agg_sd, by = c("k", "frac"))
  names(smry)[names(smry) == "ari"] <- "ari_mean"
  smry <- smry[order(smry$frac, smry$k), c("k", "frac", "ari_mean", "ari_sd", "jaccard_mean", "jaccard_min")]
  rownames(smry) <- NULL
  
  structure(list(summary = smry, replicates = rep), class = "tTstability")
}
