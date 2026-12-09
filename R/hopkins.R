#' Cluster tendency of thermochronology cooling paths
#'
#' Calculate the Hopkins statistic of distance matrices
#' to check clusterability of thermochronologic cooling paths.
#' Calculated values 0-0.3 indicate regularly-spaced data. Values around 0.5
#' indicate random data. Values 0.7-1 indicate clustered data.
#'
#' @param x either an object of class `"tTdiss"` (output of [path_diss()]), a
#' distance matrix (object `"dist"`), or a `data.frame` containing coordinates 
#' from a dimension-reducing algorithm.
#' @param m integer. Number of rows to sample from `x`. If `NULL` (the
#' default), `ceiling(n / 10)` is used, where `n` is the number of paths. This
#' is the conventional choice: the Beta(m, m) null distribution used for the
#' p-value assumes that the sample is small relative to `n`. Must be smaller
#' than `n`.
#' @param replicates integer. The Hopkins statistic depends on the random
#' sample of `m` rows and on the random uniform points. The reported statistic is
#' the mean of `replicates` independent draws (default 1000). Use [set.seed()]
#' for reproducible results.
#' @param method character. Either `"simple"` (default) or `"torus"`.
#' @param q integer. Number of metric MDS dimensions (default 2). The Hopkins 
#' statistic is computed in this space and depends on `q`. Ignored if `x` is already a 
#' matrix or data frame of coordinates.
#'
#' @returns numeric. The value of Hopkins statistic in the range of 0 and 1 and
#' its p-value (under the null hypothesis of spatial randomness). The p-value is
#' obtained from the Beta(m, m) distribution of a *single* draw. Because the 
#' reported statistic is a mean over replicates draws, which varies less than a 
#' single draw, the p-value from the single-draw null is conservative. 
#' The attributes `m`, `replicates` and `sd` (standard deviation across draws) are attached to the
#' result.
#'
#' @importFrom hopkins hopkins hopkins.pval
#' @importFrom stats cmdscale
#'
#' @details Calculates the Hopkins statistic on the transformed
#' distance matrix. 
#' A distance matrix is first embedded by metric MDS ([stats::cmdscale()], `q` 
#' dimensions). Random points are drawn uniformly in the bounding box of the 
#' configuration, as in [hopkins::hopkins()].
#'
#' @export
#'
#' @examples
#' data(tT_paths)
#' tT_paths_subset <- subset(tT_paths$paths, Comp_GOF >= 0.4)
#'
#' # calculate the dissimilarities of the paths:
#' tT_diss <- path_diss(tT_paths_subset, "Hausdorff")
#'
#' set.seed(20250411)
#' cluster_tendency(tT_diss)
#' 
#' path_diss(tT_paths_subset, "Frechet") |> cluster_tendency()
#' path_diss(tT_paths_subset, "L1") |> cluster_tendency()
#' path_diss(tT_paths_subset, "L2") |> cluster_tendency()
#' path_diss(tT_paths_subset, "Linf") |> cluster_tendency()
#' 
#' # Alternative dimension reducing algorithms can be used:
#' @examplesIf require("MASS")
#' ## Kruskal's non-metric MDS
#' tT_nmds <- MASS::isoMDS(tT_diss$diss)$points
#' cluster_tendency(tT_nmds)
#'
#' @examplesIf require("uwot")
#' ## Uniform Manifold Approximation and Projection (UMAP)  
#' tT_umap <- uwot::umap2(tT_diss$diss)
#' cluster_tendency(tT_umap)
cluster_tendency <- function(x, m = NULL, method = c("simple", "torus"), replicates = 1000L, q = 2L) {
  if (inherits(x, "tTdiss")) x <- x$diss
  
  if(inherits(x, 'dist')) {
    mds <- stats::cmdscale(x, k = q)
  } else {
    mds <- x
  }
  
  n <- nrow(mds)
  if (is.null(m)) m <- max(1L, ceiling(n / 10))
  m <- as.integer(m)
  stopifnot(m >= 1L, m < n)
  replicates <- as.integer(replicates)
  stopifnot(replicates >= 1L)
  method <- match.arg(method)
  
  hs <- vapply(seq_len(replicates), function(i) hopkins::hopkins(mds, m = m, method = method), numeric(1))
  h <- mean(hs)
  p <- hopkins::hopkins.pval(h, m)
  
  res <- stats::setNames(c(h, p), c("statistic", "p-value"))
  attr(res, "m") <- m
  attr(res, "replicates") <- replicates
  attr(res, "sd") <- if (replicates > 1L) stats::sd(hs) else NA_real_
  res
}
