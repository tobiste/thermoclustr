#' Clustering thermal histories models
#'
#' Groups t-T paths into "path families" based on the *Hausdorff* or
#' *Fr&#233;chet distance* between paths.
#'
#' @param x either an object of class `"HeFTy"` (output of [read_hefty()]), an
#' object of `"tTdiss"` (output of [path_diss()]),
#' or a `data.frame` containing the `time`, `temperature`, and `segment` columns of the
#' modeled paths.
#' @param k an integer scalar or vector with the desired number of groups.
#' Ignored when `dist` equal to `dbscan` or `hdbscan` (**see Note**).
#' @param dist character. Algorithm to calculate a dissimilarity matrix
#' (distance) for lines; either `"L1"` (the default), `"L2"`. `"Linf"`,  `"Hausdorff"` or`"Frechet"`
#' (see [path_diss()]). Only used if `x` is not already a `"tTdiss"` object.
#' @param method character. Clustering method to be applied. Currently implemented are
#' \describe{
#'  \item{`"hclust"`}{Hierarchical Clustering using [stats::hclust()], the default)}
#'  \item{`"kmeans"`}{K-Means Clustering using [stats::kmeans()])}
#'  \item{`"pam"`}{Partitioning Around Medoids using [cluster::pam()]}
#'  \item{`"dbscan"`}{Density-based Spatial Clustering of Applications with
#'  Noise (DBSCAN) using [dbscan::dbscan()] (**see Note**)}
#'  \item{`"hdbscan"`}{Hierarchical DBSCAN using [dbscan::hdbscan()]
#'  (**see Note**)}
#'  \item{`"specc"`}{Spectral Clustering using [kernlab::specc()]}
#'  \item{`"agnes"`}{Agglomerative hierarchical clustering using [cluster::agnes()]}
#'  \item{`"diana"`}{Divisive hierarchical clustering using [cluster::diana()]}
#'  \item{`"clara"`}{Clustering Large Applications using [cluster::clara()]}
#'  \item{`"fanny"`}{Fuzzy Analysis Clustering using [cluster::fanny()]}
#' }
#' @param naming character. Naming scheme for clusters. One of
#' `"asis"` (output of underlying cluster algorithm),
#' `"GOF"` (ranks of the mean GOF values within clusters), and
#' `"size"` (ranks of the size of clusters).
#' Outliers detected by `dbscan` of `hdbscan` will always named as `0`.
#' @param warn logical. Should there be a warning message if at least one cluster
#' contains less than (`threshold` * 100)% of the total paths?
#' @param threshold numeric. The significance threshold as a fraction of the
#' total amount of paths (`0.01` by default). If one cluster contains less
#' paths per total paths than this value, a warning message is created. Ignored
#' if `warn` is `FALSE`.
#' @param ... additional arguments passed to cluster method.
#'
#' @note that `dbscan` and `hdbscan` methods require `eps` and `minPts` arguments.
#' Optimal `eps` values can be visually estimated from the "knee" in a k-nearest
#' neighbor distance plot using [dbscan::kNNdistplot()]'.
#'
#' @details The methods `"hclust"`, `"diana"`, `"agnes"`, `"pam"`, `"fanny"`,
#' `"dbscan"` and `"hdbscan"` work directly on the dissimilarities between paths.
#' The methods `"kmeans"`, `"clara"` and `"specc"` are feature-based
#' algorithms: they are applied to the rows of the dissimilarity matrix, i.e.
#' every path is described by its dissimilarities to all paths, and the
#' Euclidean (`"kmeans"`, `"clara"`) or kernel (`"specc"`) distances between
#' these profiles are used instead of the dissimilarities themselves. Their
#' results can therefore differ from the other methods even for the same
#' dissimilarity matrix. The average silhouette width (see [path_nbclust()]) is
#' always calculated from the original dissimilarities.
#'
#' If you want to use a different clustering method that is not built
#' in the current version of `thermoclustr`, you can use the distance matrix
#' produced by [path_diss()] and feed your cluster algorithm.
#'
#' @return a data.frame with the path `segment` (integer) and `cluster` (factor)
#' @export
#'
#' @importFrom sf st_as_sf st_distance
#' @importFrom dplyr summarise group_by left_join right_join join_by count transmute min_rank row_number mutate
#' @importFrom stats hclust cutree as.dist kmeans
#' @importFrom cluster pam agnes diana clara fanny
#' @importFrom kernlab specc
#' @importFrom dbscan dbscan hdbscan
#'
#' @seealso [path_diss()] for calculating dissimilarities and [path_nbclust()]
#' for determining the optimal number of clusters.
#'
#' @examples
#' data(tT_paths)
#' tT_paths$paths <- subset(tT_paths$paths, Comp_GOF >= 0.4)
#'
#' # cluster the paths
#' cluster_paths(tT_paths, k = 3)
cluster_paths <- function(
    x, k,
    dist = c("Linf", "L1", "L2", "Hausdorff", "Frechet", "Time"),
    method = c("hclust", "kmeans", "pam", "dbscan", "hdbscan", "specc", "diana", "agnes", "clara", "fanny"),
    naming = c("asis", "GOF", "size"),
    warn = TRUE,
    threshold = 0.01,
    ...) {
  segment <- Comp_GOF <- mean_GOF <- cluster_sort <- n <- segment <- cluster <- NULL

  naming <- match.arg(naming)
  method <- match.arg(method)
  dist <- match.arg(dist)

  stopifnot(inherits(x, "HeFTy") || inherits(x, "tTdiss") || inherits(x, "data.frame"))

  has_GOF <- inherits(x, "HeFTy") || inherits(x, "data.frame")
  if (has_GOF) {
    # dat <- x
    paths_GOF <- x$paths
    x <- path_diss(x, dist)
  }

  dmat <- x$diss
  paths <- x$paths

  cl <- switch(method,
    hclust = path_hcut(dmat, k = k, FUN = stats::hclust, ...)$cluster,
    diana = path_hcut(dmat, k = k, FUN = cluster::diana, ...)$cluster,
    agnes = path_hcut(dmat, k = k, FUN = cluster::agnes, ...)$cluster,
    kmeans = stats::kmeans(dmat, centers = k, ...)$cluster,
    pam = cluster::pam(dmat, k = k, ...)$clustering,
    dbscan = dbscan::dbscan(dmat, ...)$cluster,
    hdbscan = dbscan::hdbscan(dmat, ...)$cluster,
    specc = as.integer(kernlab::specc(as.matrix(dmat), centers = k, ...)),
    clara = cluster::clara(as.matrix(dmat), k = k, ...)$clustering,
    fanny = cluster::fanny(dmat, k = k, ...)$clustering
  )


  res <- data.frame(segment = paths$segment, cluster = as.factor(cl))

  if (naming == "GOF" && has_GOF) {
    outliers <- res |> dplyr::filter(as.integer(cluster) == 0)
    res <- res |>
      dplyr::filter(as.integer(cluster) > 0) |>
      dplyr::left_join(paths_GOF, dplyr::join_by(segment)) |>
      dplyr::group_by(cluster) |>
      dplyr::summarise(
        mean_GOF = mean(Comp_GOF), .groups = "drop"
      ) |>
      dplyr::mutate(cluster_sort = as.factor(dplyr::min_rank(mean_GOF))) |>
      # dplyr::select(-mean_GOF) |>
      dplyr::right_join(res, dplyr::join_by(cluster)) |>
      dplyr::transmute(segment, cluster = cluster_sort) |>
      dplyr::bind_rows(outliers)
  } else if (naming == "size") {
    outliers <- res |> dplyr::filter(as.integer(cluster) == 0)
    res <- res |>
      dplyr::filter(as.integer(cluster) > 0) |>
      dplyr::count(cluster) |>
      dplyr::mutate(cluster_sort = as.factor(dplyr::min_rank(n))) |>
      dplyr::right_join(res, dplyr::join_by(cluster)) |>
      dplyr::transmute(segment, cluster = cluster_sort) |>
      dplyr::bind_rows(outliers)
  }

  if (isTRUE(warn)) {
    count.cluster <- count_cluster(res)

    n.cluster <- length(count.cluster)
    percentage.cluster <- count.cluster / sum(count.cluster)

    if (any(percentage.cluster < threshold)) {
      warning(paste0("Cluster with less than ", threshold * 100, "% of total paths detected \U1F622"))
    }
  }

  # if(has_GOF){
  #   dat$cluster <- dplyr::left_join(res, dat$paths, by = 'segment')
  #   res <- dat
  # }
  #
  res
}

#' Count the number of paths in each cluster
#'
#' Helper function to calculate the paths in each cluster and give a warning
#' message if one cluster contains not enough paths to be considered significant
#'
#' @param x data.frame with a `$cluster` column
#'
#' @export
#' @return named array of integers, the number of paths in each cluster
#' @examples
#' data(tT_paths)
#' tT_paths$paths <- subset(tT_paths$paths, Comp_GOF >= 0.4)
#'
#' # cluster the paths
#' res <- cluster_paths(tT_paths, k = 3)
#' count_cluster(res)
count_cluster <- function(x) split(x, x$cluster) |> sapply(nrow)


#' Hierarchical Clustering of Cooling Paths
#'
#' Convenience function to compute hierarchical clustering and cut the tree into k clusters
#'
#' @param x an object of class `"HeFTy"`, `"tTdiss`" or `"dist"` (dissimilarity matrix).
#' @param k integer. number of clusters to be generated
#' @param FUN hierarchical clustering function to be used, i.e. one of
#' [stats::hclust()] (the default), [cluster::agnes()], [cluster::diana()]).
#' @param ... optional arguments past to `hc_func`
#'
#' @returns an object of class `"hcut"` containing the result of the standard
#' function used (read the documentation of [stats::hclust()], [cluster::agnes()], [cluster::diana()]).
#'
#' It includes also
#' \describe{
#' \item{cluster}{the cluster assignment of observations after cutting the tree}
#' \item{nbclust}{the number of clusters}
#' \item{size}{the size of clusters}
#' }
#'
#' @importFrom stats hclust cutree
#' @importFrom cluster agnes diana
#'
#' @export
#'
#' @examples
#' data(tT_paths)
#' tT_paths_subset <- subset(tT_paths$paths, Comp_GOF >= 0.4)
#'
#' # calculate the dissimilarities of the paths:
#' tT_diss <- path_diss(tT_paths_subset)
#' path_hcut(tT_diss$diss, 3)
path_hcut <- function(x, k, FUN = stats::hclust, ...) {
  if (inherits(x, "HeFTy")) x <- path_diss(x)
  if (inherits(x, "tTdiss")) x <- x$diss
  stopifnot(inherits(x, "dist") && is.numeric(k))

  hc <- FUN(x, ...)

  hc.cut <- stats::cutree(hc, k = k)
  hc$cluster <- hc.cut
  hc$nbclust <- k

  hc$size <- tabulate(hc.cut, nbins = k)
  class(hc) <- c(class(hc), "hcut")
  hc
}