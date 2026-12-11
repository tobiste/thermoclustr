#' Convenience function to find average silhouette width in cluster
#'
#' @param d distance matrix
#' @param integer vector with *k* different integer cluster codes
#'
#' @returns numeric. The average silhouette width
#' @noRd
#'
#' @importFrom cluster silhouette
#'
#' @examples
#' # example data
#' data(tT_paths)
#' tT_paths_subset <- subset(tT_paths$paths, Comp_GOF >= 0.4) |> path_diss()
#' .get_ave_sil_width(tT_paths_subset$diss, cluster = kmeans(dmat, 3)$cluster)
#' .get_ave_sil_width(tT_paths_subset$diss, cluster = path_hcut(dmat, 3)$cluster)
.get_ave_sil_width <- function(d, cluster) {
  ss <- cluster::silhouette(x = cluster, dist = d)
  mean(ss[, 3])
}


#' Optimal number of clusters
#'
#' Determines the optimal number of clusters in a
#' dissimilarity matrix using *average silhouette width*.
#'
#' @param x either an object of class `"HeFTy"` (output of [read_hefty()]),
#' `"tTdiss` (output of [path_diss()]), or
#' a `data.frame` containing the `time`, `temperature`, and `segment` columns
#' of the modeled paths. If `x` is not a `"tTdiss"` object, it will be
#' calculated first by [path_diss()] using its default settings.
#' @param FUNcluster cluster function. Default is [cluster::pam()].
#' @param k.max integer. the maximum number of clusters to consider, must be at least two.
#' @param n.threshold integer. If the number of paths is greater than this value,
#' a random sample of size `n.threshold` of paths will be selected from the
#' dissimilarity matrix to determine the optimal number of clusters.
#' Must be greater than `k.max`. Default is `Inf`, i.e., no sampling.
#' Consider to specify this parameter if processing takes too much time.
#' @param linecolor line color
#' @param ... optionally further arguments for `FUNcluster`
#'
#' @returns list. `$optimal` (integer) is the optimal number
#' of clusters, `$asw` is the named vector of average silhouette widths for
#' `k = 1, ..., k.max` (`k = 1` is set to 0 by convention), and `$plot` is a
#' ggplot showing the average silhouette width for each number of clusters.
#' @export
#' 
#' @seealso [gap_statistic()]
#'
#' @importFrom ggplot2 ggplot geom_line geom_point aes labs geom_vline
#'
#' @examples
#' # example data
#' data(tT_paths)
#' set.seed(20250411)
#' res1 <- path_nbclust(tT_paths, n.threshold = 100, FUNcluster = cluster::fanny)
#' res1
#'
#' tT_paths_subset <- subset(tT_paths$paths, Comp_GOF >= 0.4)
#' res2 <- path_nbclust(tT_paths_subset)
#' res2
path_nbclust <- function(x,
                         FUNcluster = cluster::pam,
                         k.max = 10,
                         n.threshold = Inf,
                         linecolor = "#B63679FF",
                         ...) {
  if (inherits(x, "HeFTy") || inherits(x, "data.frame")) {
    if (inherits(x, "data.frame")) {
      stopifnot(all(c("time", "temperature", "segment") %in% colnames(x)))
    }
    x <- path_diss(x)
  } else if (!inherits(x, "tTdiss")) {
    stop("Input `x` must be of class 'HeFTy', 'tTdiss', or 'data.frame' with columns 'time', 'temperature', and 'segment'.")
  }

  y <- clusters <- cluster <- NULL

  diss <- x$diss

  n_paths <- nrow(diss)
  stopifnot(n_paths > k.max)
  stopifnot(k.max >= 2)
  stopifnot(is.numeric(n.threshold))

  # cluster only a subset:
  if (n_paths > n.threshold) {
    stopifnot(n.threshold > k.max)
    diss_mat <- as.matrix(diss)
    rnd <- sample(1:n_paths, size = n.threshold)
    diss_mat <- diss_mat[rnd, rnd]
    diss <- as.dist(diss_mat)
  }

  v <- sapply(2:k.max, function(i) {
    clust <- FUNcluster(diss, i, ...)
    .get_ave_sil_width(diss, clust$cluster)
  })
  v <- c(0, v) # k = 1: silhouette width is undefined and set to 0 by convention
  names(v) <- seq_len(k.max)

  optimal_nbc <- unname(which.max(v))

  silh_plot <- data.frame(
    clusters = as.factor(1:k.max),
    y = v,
    stringsAsFactors = TRUE
  ) |>
    ggplot(aes(x = clusters, y = y)) +
    geom_line(group = 1) +
    geom_point() +
    labs(
      title = "Optimal number of clusters",
      x = "Number of clusters (k)",
      y = "Average silhouette width"
    ) +
    geom_vline(xintercept = which.max(v), linetype = 2, color = linecolor)

  return(list(optimal = optimal_nbc, asw = v, plot = silh_plot))
}


