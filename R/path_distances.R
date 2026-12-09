#' Dissimilarity of thermochronology cooling paths
#'
#' Calculates the dissimilarity matrix and Hopkins statistic for
#' thermochronology cooling paths using the *Hausdorff* or *Fréchet*
#' distance (path shape), or the time-parameterised *L1*, *L2* and *Chebyshev*
#' (L∞) distances (thermal state).
#'
#' @param x either an object of class `"HeFTy"` (output of [read_hefty()]) or
#' a `data.frame` containing the `time`, `temperature`, and `segment` columns of the modeled paths.
#' @param dist character. Distance between two paths: `"L1"` (the default),
#' `"L2"`, `"Linf"` (alias `"Time"`), `"Hausdorff"` or `"Frechet"`. See Details.
#' `"L1"`, `"L2"` and `"Linf"` require that all paths share a common time
#' interval (see [crop_paths()]).
#' @param scale either `"auto"` (the default), `"none"` (raw units, i.e. Ma and
#' °C), `"range"` (time and temperature are each divided by their range in
#' `x`), `"uncertainty"` (time and temperature are expressed in units of their
#' uncertainties, see Details and `sigma_time`, `sigma_temp`), or a numeric
#' vector of length 2 with the divisors for time and temperature (e.g., the
#' ranges of the constraint boxes, `c(400, 250)`).
#' With `"auto"`, time is divided by its range in `x`, and temperature is also
#' divided by its range for `"Hausdorff"` and `"Frechet"`. For `"L1"`, `"L2"` and
#' `"Linf"` the temperature stays in °C; time scaling has no effect on these
#' distances. Scaling is applied to the geometry used for `"Hausdorff"` and
#' `"Frechet"` only; the returned `paths` remain in original units.
#' @param sigma_time numeric vector of length 2 (`c(rel = , abs = )`, or
#' unnamed in that order). Age uncertainty used for `scale = "uncertainty"`:
#' relative part (fraction of the age, default `0.10`) and absolute floor in Ma
#' (default `1`) that applies to young ages.
#' @param sigma_temp numeric. Temperature uncertainty (resolution) in °C
#' used for `scale = "uncertainty"`. Default is `10`.
#' @param sigma_step numeric. For `scale = "uncertainty"`, the paths are
#' subdivided into pieces of at most `sigma_step` uncertainty units before the
#' time axis is transformed (default `0.25`). Smaller values follow the curved
#' time axis more closely and take longer. The default `0.25` was chosen because
#' coarser subdivisions changed the cluster assignments of weakly structured
#' data (see the discretization test in the reviewer test script).
#' @param densify numeric. Optional value between `0` and `1` that densifies the
#' geometry in GEOS (Hausdorff only; `1` adds no points). `max_spacing` is the
#' preferred way to densify. Default is `0`.
#' @param simplify numeric. Optional tolerance parameter to specify the
#' amount of simplification of path geometries in order to save processing time.
#' The tolerance is in the same unit as temperature and should relate to the
#' expected temperature spread.
#' The simplification is applied before the densification.
#' Some good values are `0.5`, `2.5`, `5`, and `10`. Default is `0` (no simplification).
#' @param max_spacing numeric. Maximum spacing (in Ma and °C, Euclidean
#' length along the path, measured before `scale` is applied) to which every
#' path is subdivided before the `"Hausdorff"` distance is computed. The default
#' `1` gives pieces of at most one Ma and one °C. Subdivision adds no
#' information; it makes the Hausdorff distance independent of the number and
#' placement of the vertices written by the inversion program. Use `0` to use
#' the original vertices only. Ignored for `scale = "uncertainty"` (see
#' `sigma_step`) and for all other distances, which are exact on the vertices.
#' @param normalize logical. Only for `dist = "L1"` and `"L2"`. `TRUE` (the
#' default) divides the integral by the length of the common time interval, as
#' in the manuscript, so the result is the mean absolute (`L1`) or root-mean-square
#' (`L2`) temperature difference in °C. `FALSE` omits this factor: `L1` is
#' then in Ma x °C and `L2` in °C x Ma<sup>1/2</sup>. Rescaling
#' all distances by a constant does not change the clusters.
#' @param q integer. Number of metric MDS dimensions (default `2`). 
#' @param ... (optional) arguments passed to [cluster_tendency()].
#'
#' @note Time must be given in Ma and temperature in °C. With the default
#' `scale = "auto"`, time is divided by its range in the data (see `scale`).
#'
#' `path_diss_parallel()` returns the same dissimilarities as
#' `path_diss()` but distributes the pairwise calculations over the workers of
#' the current `future` plan (see [use_parallel()]).
#'
#' @returns `tTdiss` object, i.e. a list containing
#' \describe{
#' \item{`paths`}{t-T paths as `sf` object in time-temperature space}
#' \item{`diss`}{the \eqn{n \times n} dissimilarity matrix (\eqn{n} is number of paths)}
#' \item{`dist`}{the distance used}
#' \item{`hopkins`}{the Hopkins statistic and its p-value.}
#' \item{`mds`}{the multidimensional scaling coordinates of the dissimilarity matrix}
#' \item{`scale`}{the divisors used for time and temperature}
#' }
#'
#' @details
#' A path is a piecewise-linear curve in the (time, temperature) plane. With
#' \eqn{\|\cdot\|}{||.||} the Euclidean norm (after optional scaling), the
#' dissimilarity between two paths \eqn{A} and \eqn{B} is one of:
#'
#' \describe{
#'   \item{`"Hausdorff"`}{The largest distance from a point of one path to the
#'   nearest point of the other path,
#'   \deqn{d_H(A,B) = \max\left\{\sup_{a\in A}\inf_{b\in B}\|a-b\|,\;
#'   \sup_{b\in B}\inf_{a\in A}\|a-b\|\right\}}{d_H(A,B) = max(sup_a inf_b |a-b|, sup_b inf_a |a-b|)}
#'   Paths are treated as sets of points on their curves; the order along the
#'   paths is ignored.}
#'   \item{`"Frechet"`}{The shortest "leash" that allows a point moving along
#'   \eqn{A} and a point moving along \eqn{B} to traverse both paths from start
#'   to end without moving backwards,
#'   \deqn{d_F(A,B) = \inf_{\alpha,\beta}\max_{\tau\in[0,1]}
#'   \|A(\alpha(\tau)) - B(\beta(\tau))\|}{d_F(A,B) = inf_{alpha,beta} max_tau |A(alpha(tau)) - B(beta(tau))|}
#'   where \eqn{\alpha} and \eqn{\beta} are continuous, non-decreasing maps of
#'   \eqn{[0,1]} onto itself. \eqn{\tau} is the progress of the joint traversal,
#'   not time. It is computed exactly for piecewise-linear paths (Alt and
#'   Godau, 1995).}
#'   \item{`"Linf"` (alias `"Time"`)}{The Chebyshev (\eqn{L_\infty}{L-infinity},
#'   maximum T) distance: the largest temperature difference at the same time,
#'   \deqn{d_\infty(A,B) = \max_{t\in[t_0,t_1]}|T_A(t) - T_B(t)|}{d_inf(A,B) = max_t |T_A(t) - T_B(t)|}
#'   on the common time interval \eqn{[t_0,t_1]}. It is the Fréchet distance
#'   with the identity as fixed parameterisation, is exact for piecewise-linear
#'   paths, and is independent of the time unit.}
#'   \item{`"L1"`}{The \eqn{L_1}{L1} distance: the average absolute temperature
#'   difference between two paths at the same time,
#'   \deqn{d_1(A,B) = \frac{1}{t_1 - t_0}\int_{t_0}^{t_1}|T_A(t) - T_B(t)|\,dt}{d_1(A,B) = 1/(t_1 - t_0) * integral_{t_0}^{t_1} |T_A(t) - T_B(t)| dt}
#'   on the common time interval \eqn{[t_0,t_1]}. Every part of the paths
#'   contributes, so a single vertex or a short excursion has little influence.
#'   The integral is exact for piecewise-linear paths: between neighburing
#'   vertex times the difference \eqn{T_A - T_B} is linear, and where it changes
#'   sign both triangles on either side of the crossing are added.}
#'   \item{`"L2"`}{The \eqn{L_2}{L2} distance: the root-mean-square temperature
#'   difference between two paths at the same time,
#'   \deqn{d_2(A,B) = \left(\frac{1}{t_1 - t_0}\int_{t_0}^{t_1}\left(T_A(t) - T_B(t)\right)^2dt\right)^{1/2}}{d_2(A,B) = (1/(t_1 - t_0) * integral_{t_0}^{t_1} (T_A(t) - T_B(t))^2 dt)^(1/2)}
#'   on the common time interval \eqn{[t_0,t_1]}. Squaring weights large
#'   deviations more strongly than `"L1"`, but less strongly than the maximum
#'   in `"Linf"`. The integral is exact for piecewise-linear paths, since the
#'   integrand is a quadratic polynomial between neighbouring vertex times.}
#' }
#'
#' `"L1"`, `"L2"` and `"Linf"` compare the paths at the same time. For the
#' normalised distances (`normalize = TRUE`), Jensen's inequality gives
#' \deqn{d_1(A,B) \le d_2(A,B) \le d_\infty(A,B).}{d_1(A,B) <= d_2(A,B) <= d_inf(A,B).}
#' For the shape distances on a common time interval,
#' \deqn{d_H(A,B) \le d_F(A,B) \le d_\infty(A,B).}{d_H(A,B) <= d_F(A,B) <= d_inf(A,B).}
#'
#' 
#' With `scale = "uncertainty"`, the distances are expressed in units of
#' the data uncertainties, so that they are unit-free. The temperature axis is
#' divided by `sigma_temp`. The age uncertainty is
#' \eqn{\sigma(t) = \sqrt{a^2 + \rho^2 t^2}} with the absolute floor
#' \eqn{a} and the relative part \eqn{\rho} (`sigma_time`), and the time axis is
#' measured in units of this local uncertainty,
#' \eqn{u(t) = \mathrm{asinh}(\rho t / a) / \rho}, which is
#' about \eqn{t/a} for young ages and logarithmic for old ages. Because this
#' transformation is not linear, straight path segments become curves; the paths
#' are therefore subdivided before they are transformed.
#'
#' The algorithm calculates the pairwise dissimilarities between the n
#' paths and creates a n x n matrix.
#' A large number of paths may end up in very long processing times and can
#' cause memory issues.
#' Thus, it is recommended to filter the paths beforehand using either
#' [crop_paths()] or [subset()] to, for example,
#' include only paths with large GOF (see examples),
#' or create a random subset using, e.g., [sample()] (see examples).
#' Additionally,
#' the `simplify` parameter can be adjusted to reduce the number of vertices
#' along the paths to speed up the processing time.
#'
#' @references
#' Hausdorff, F. (1914). Grundzüge der Mengenlehre. Veit, Leipzig.
#'
#' Alt, H. and Godau, M. (1995). Computing the Fréchet distance between two
#' polygonal curves. International Journal of Computational Geometry and
#' Applications, 5, 75-91.
#'
#' Taha, A. A. and Hanbury, A. (2015). An efficient algorithm for calculating
#' the exact Hausdorff distance. IEEE Transactions on Pattern Analysis and
#' Machine Intelligence, 37, 2153-2163.
#'
#' @importFrom sf st_simplify st_distance st_as_sf st_cast sf_use_s2
#' @name path_diss
#'
#' @seealso [plot.tTdiss()]
#'
#' @export
#'
#' @examples
#' data(tT_paths)
#' tT_paths_subset <- subset(tT_paths$paths, Comp_GOF >= 0.4)
#'
#' # calculate the dissimilarities of the paths (default: L1):
#' tT_diss <- path_diss(tT_paths_subset)
#'
#' # the `diss` object of the output can be used for clustering using any
#' # available cluster algorithm, e.g.:
#' cl <- stats::kmeans(tT_diss$diss, centers = 2)
#' print(cl)
#'
#' # Plot the dissimilarities and cluster in a MDS plot:
#' plot(tT_diss, col = cl$cluster)
#'
#' # using a random subset of paths (in case of too large data)
#' set.seed(20250411)
#'
#' ## select 100 random path segments:
#' random_segments <- sample(unique(tT_paths$paths$segment), size = 200)
#' tT_paths_rnd <- subset(tT_paths$paths, segment %in% random_segments)
#'
#' path_diss(tT_paths_rnd, "Hausdorff", max_spacing = .5) |> plot(main = "Hausdorff")
#' path_diss(tT_paths_rnd, "Frechet") |> plot(main = "Frechet")
#' path_diss(tT_paths_rnd, "L1") |> plot(main = "L1")
#' path_diss(tT_paths_rnd, "L2") |> plot(main = "L2")
#' path_diss(tT_paths_rnd, "Linf") |> plot(main = "Linf")
#'
#' \dontrun{
#' use_parallel(TRUE)
#' path_diss_parallel(tT_paths_rnd, dist = "Frechet")
#' use_parallel(FALSE)
#' }
NULL

#' @rdname path_diss
path_diss <- function(x, dist = c("L1", "L2", "Linf", "Hausdorff", "Frechet", "Time"), densify = 0, simplify = 0, scale = "auto",
                      sigma_time = c(rel = 0.10, abs = 1), sigma_temp = 10, sigma_step = 0.25, max_spacing = 1, normalize = TRUE, q = 2, ...) {
  if (inherits(x, "HeFTy")) x <- x$paths
  stopifnot(inherits(x, "data.frame") & c("time", "temperature", "segment") %in% colnames(x))
  dist <- match.arg(dist)
  dist_name <- if (dist == "Time") "Linf" else dist   # "Time" is an alias of "Linf"
  engine <- if (dist == "Linf") "Time" else dist      # internal name of the uniform distance
  
  scale <- resolve_scale(scale, x, engine, sigma_time, sigma_temp, sigma_step)
  x_dist <- path_distances_R(x, engine, densify, simplify, scale, max_spacing, normalize)
  
  paths <- x_dist$paths
  dmat <- x_dist$dmat
  
  # Hopkins statistics
  h <- cluster_tendency(dmat, q = q, ...)
  
  # MDS
  paths_mds <- stats::cmdscale(dmat, k = q)
  rownames(paths_mds) <- paths$segment
  
  res <- list(paths = paths, diss = dmat, hopkins = h, dist = dist_name, mds = paths_mds, scale = scale)
  class(res) <- append(class(res), "tTdiss")
  return(res)
}

#' @rdname path_diss
#' @export
path_diss_parallel <- function(x, dist = c("L1", "L2", "Linf", "Hausdorff", "Frechet", "Time"), densify = 0, simplify = 0, scale = "auto",
                               sigma_time = c(rel = 0.10, abs = 1), sigma_temp = 10, sigma_step = 0.25, max_spacing = 1, normalize = TRUE, q = 2, ...) {
  if (inherits(x, "HeFTy")) x <- x$paths
  stopifnot(inherits(x, "data.frame") & c("time", "temperature", "segment") %in% colnames(x))
  dist <- match.arg(dist)
  dist_name <- if (dist == "Time") "Linf" else dist   # "Time" is an alias of "Linf"
  engine <- if (dist == "Linf") "Time" else dist      # internal name of the uniform distance
  
  scale <- resolve_scale(scale, x, engine, sigma_time, sigma_temp, sigma_step)
  x_dist <- path_distances_R_parallel(x, engine, densify, simplify, scale, max_spacing, normalize)
  
  paths <- x_dist$paths
  dmat <- x_dist$dmat
  
  # Hopkins statistics
  h <- cluster_tendency(dmat, q = q, ...)
  
  # MDS
  paths_mds <- stats::cmdscale(dmat, k = q)
  rownames(paths_mds) <- paths$segment
  
  res <- list(paths = paths, diss = dmat, hopkins = h, dist = dist_name, mds = paths_mds, scale = scale)
  class(res) <- append(class(res), "tTdiss")
  return(res)
}


# path_dissC <- function(x, dist = c("Hausdorff", "Frechet"), simplify = 0, ...) {
#   if (inherits(x, "HeFTy")) x <- x$paths
#   stopifnot(inherits(x, "data.frame"))
#   
#   x_dist <- path_distances_C(x, dist, simplify)
#   
#   paths <- x_dist$paths
#   dmat <- x_dist$dmat
#   
#   # Hopkins statistics
#   h <- cluster_tendency(dmat, ...)
#   
#   # MDS
#   paths_mds <- stats::cmdscale(dmat)
#   rownames(paths_mds) <- paths$segment
#   
#   res <- list(paths = paths, diss = dmat, hopkins = h, dist = dist, mds = paths_mds)
#   class(res) <- append(class(res), "tTdiss")
#   return(res)
# }


CPL_geos_dist <- utils::getFromNamespace("CPL_geos_dist", "sf")

#' Helper function to calculate distances between paths
#'
#' @param x an `sf` linestring object with geometries of paths.
#' @param which character. Either `"Hausdorff"` (the default) or `"Frechet"`.
#' @param par numeric. tolerance parameter for distance calculation
#' @param fast logical. 
#'
#' @returns a `dist` object with the pairwise distances between paths.
#' @noRd
path_distances <- function(x, which = c("Hausdorff", "Frechet"), par = 0, fast = FALSE) {
  x <- sf::st_geometry(x)
  # GEOS returns wrong values for the discrete Frechet distance of densified paths
  # (checked against an exact dynamic program); Frechet always uses the exact
  # continuous C++ routine (Alt and Godau)
  if (identical(which, "Frechet")) return(hausdorff_fast(x, "Frechet"))
  if (fast && identical(which, "Hausdorff") && par == 0) return(hausdorff_fast(x))
  CPL_geos_dist(x, x, which, par) |> as.dist()
}

#' Is the point-to-point Hausdorff routine appropriate?
#'
#' Only for numerically scaled paths densified with `max_spacing`. GEOS measures
#' from vertices to the segments of the other path, the fast routine from points
#' to points; they differ by at most half the spacing (about 1e-3 for the data
#' tested at a spacing of 1). For the original vertices (`max_spacing = 0`) and
#' for the uncertainty scale (fine `sigma_step`), GEOS is kept.
#' @noRd
use_fast <- function(scale, max_spacing) {
  is.null(attr(scale, "uncertainty")) && !is.null(max_spacing) && !is.na(max_spacing) && max_spacing > 0
}

#' Discrete Hausdorff distance between point sets (early termination)
#'
#' Exact Hausdorff distance between the vertices of the paths (point to point),
#' computed with the early-break algorithm of Taha and Hanbury (2015).
#' @param x `sfc` of LINESTRINGs.
#' @returns a `dist` object.
#' @useDynLib thermoclustr, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @noRd
hausdorff_fast <- function(x, which = "Hausdorff") {
  mats <- lapply(x, function(l) unclass(l)[, 1:2, drop = FALSE])
  d <- if (identical(which, "Frechet")) pairwise_frechet_continuous_cpp(mats) else pairwise_hausdorff_early_cpp(mats)
  attr(d, "Size") <- length(mats)
  attr(d, "Diag") <- FALSE
  attr(d, "Upper") <- FALSE
  class(d) <- "dist"
  d
}

#' Fixed spacing used for a distance (none for Frechet, which is exact on the vertices)
#' @noRd
spacing_for <- function(dist, max_spacing) if (identical(dist, "Frechet")) 0 else max_spacing

path_distances_R <- function(x, dist = c("L1", "L2", "Hausdorff", "Frechet", "Time"), 
                             densify = 0, simplify = 0, scale = c(time = 1, temperature = 1), max_spacing = 0, normalize = TRUE){
  dist <- match.arg(dist)
  
  old_s2 <- suppressMessages(sf::sf_use_s2(FALSE))
  on.exit(suppressMessages(sf::sf_use_s2(old_s2)), add = TRUE)
  
  paths <- suppressMessages(paths2lines(x, simplify))
  
  if (dist %in% c("Time", "L1", "L2")) {
    dmat <- path_dist_time(x, as.character(paths$segment), scale_T = scale[["temperature"]],
                           which = dist, normalize = normalize)
  } else {
    dmat <- suppressMessages(path_distances(scale_path_geometry(paths, scale, spacing_for(dist, max_spacing)), which = dist, par = densify, fast = use_fast(scale, max_spacing)))
  }
  
  return(list(paths = paths, dmat = dmat))
}

#' Pairwise path distances computed in parallel
#'
#' Uses the same routines as `path_distances_R()` (C++ for Fréchet and for the
#' fast Hausdorff distance, GEOS otherwise), so that the result is identical to the
#' serial version. Only the lower triangle is
#' computed (row `i` against paths `1..(i-1)`), and rows are interleaved across
#' chunks to balance the workload.
#' @noRd
#' @importFrom future.apply future_lapply
path_distances_R_parallel <- function(x, dist = c("L1", "L2", "Hausdorff", "Frechet", "Time"), 
                                      densify = 0, simplify = 0, scale = c(time = 1, temperature = 1), 
                                      max_spacing = 0, normalize = TRUE) {
  dist <- match.arg(dist)
  
  suppressMessages({
    sf::sf_use_s2(FALSE)
    paths <- paths2lines(x, simplify)
    sf::sf_use_s2(TRUE)
  })
  
  if (dist %in% c("Time", "L1", "L2")) {
    return(list(paths = paths, dmat = path_dist_time(x, as.character(paths$segment),
                                                     scale_T = scale[["temperature"]], which = dist, normalize = normalize)))
  }
  
  geom <- sf::st_geometry(scale_path_geometry(paths, scale, spacing_for(dist, max_spacing)))
  n <- length(geom)
  stopifnot(n >= 2L)
  
  if (dist == "Frechet" || (densify == 0 && dist == "Hausdorff" && use_fast(scale, max_spacing))) {
    # the C++ routines are faster than distributing the GEOS calls
    return(list(paths = paths, dmat = hausdorff_fast(geom, dist)))
  }
  
  n_chunks <- max(1L, min(n - 1L, 4L * future::nbrOfWorkers()))
  chunks <- split(2:n, rep_len(seq_len(n_chunks), n - 1L))
  
  rows <- future.apply::future_lapply(chunks, function(idx) {
    lapply(idx, function(i) {
      as.vector(CPL_geos_dist(geom[i], geom[seq_len(i - 1L)], dist, densify))
    })
  })
  
  out <- matrix(0, n, n)
  for (k in seq_along(chunks)) {
    for (j in seq_along(chunks[[k]])) {
      i <- chunks[[k]][j]
      out[i, seq_len(i - 1L)] <- rows[[k]][[j]]
    }
  }
  
  return(list(paths = paths, dmat = stats::as.dist(out)))
}

# path_distances_C <- function(x, dist = c("Hausdorff", "Frechet"), simplify = 0){
#   segment <- NULL
#   
#   suppressMessages({
#     sf::sf_use_s2(FALSE)
#     paths <- paths2lines(x, simplify)
#     sf::sf_use_s2(TRUE)
#   })
#   paths_mat <- split(paths, paths$segment) |>
#     lapply(sf::st_coordinates) |> 
#     lapply(function(i){
#       as.matrix(select(x, time, temperature))
#     })
#   
#   dist <- match.arg(dist)
#   dmat <- switch(dist,
#     Hausdorff = hausdorff_list_C(paths_mat),
#     Frechet = disc_frechet_list_C(paths_mat)
#   )
# 
#   return(list(paths = paths, dmat = dmat))
# }


paths2lines <- function(x, simplify = 0){
  sf::st_as_sf(x, coords = c("time", "temperature")) |>
    dplyr::group_by(dplyr::across(dplyr::all_of("segment"))) |>
    dplyr::summarise(do_union = FALSE) |>
    sf::st_cast("LINESTRING") |>
    sf::st_simplify(dTolerance = simplify)
}



#' Hausdorff Distance
#'
#' Hausdorff distance (aka Hausdorff dimension)
#'
#' @param P,Q numerical matrices, representing points in an m-dim. space.
#'
#' @returns A single scalar, the Hausdorff distance (dimension).
#'
#' @name hausdorff
#'
#' @examples
#' P <- matrix(c(1, 1, 2, 2, 5, 4, 5, 4), 4, 2)
#' Q <- matrix(c(4, 4, 5, 5, 2, 1, 2, 1), 4, 2)
#' hausdorff(P, Q)
NULL

#' @rdname hausdorff
#' @export
hausdorff <- function(P, Q) {
  max(
    directed_hausdorff(P, Q),
    directed_hausdorff(Q, P)
  )
}

#' @rdname hausdorff
#' @export
#' @importFrom RANN nn2
directed_hausdorff <- function(P, Q) {
  nn <- RANN::nn2(Q, query = P, k = 1)
  max(nn$nn.dists)
}


#' Hausdorff distance matrix
#'
#' @param x list of matrices or vectors, each representing a segment of a path.
#'
#' @returns distance matrix
#' 
#' @noRd 
#' @importFrom future.apply future_sapply
#'
#' @examples
#' tT_paths_subset <- subset(tT_paths$paths, Comp_GOF >= 0.2)
#' tT_paths_list <- split(tT_paths_subset, tT_paths_subset$segment) |> lapply(function(x) {
#'   as.matrix(select(x, time, temperature))
#' })
#' hausdorff_list_parallel(tT_paths_list)
hausdorff_list_parallel <- function(x) {
  keep <- vapply(x, function(m)
    !is.null(m) && length(m) > 0L,
    logical(1))
  
  mats <- x[keep]
  n <- length(mats)
  
  combs <- which(lower.tri(matrix(0, n, n)), arr.ind = TRUE)
  
  d <- future_sapply(
    seq_len(nrow(combs)),
    function(k) {
      i <- combs[k,1]
      j <- combs[k,2]
      hausdorff(mats[[i]], mats[[j]])
    }
  )
  
  out <- matrix(0, n, n)
  out[lower.tri(out)] <- d
  
  as.dist(out)
}