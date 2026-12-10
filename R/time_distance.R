#' Resolve the axis scaling used for path distances
#'
#' @param scale `"auto"` (default), `"none"` (raw time in Ma and temperature in
#' degrees C), `"range"` (each axis is divided by its range in `x`),
#' `"uncertainty"` (time and temperature are expressed in units of their
#' uncertainty, see [path_diss()]), or a numeric vector of length 2 giving the
#' divisors for time and temperature, e.g. the ranges of the constraint boxes
#' (`c(400, 250)`). `"auto"` divides time by its range in `x`; temperature is
#' divided by its range only for the shape distances `"Hausdorff"` and
#' `"Frechet"`. The time-based distances (`"L1"`, `"L2"`, `"Time"`) use only the
#' temperature divisor, which is 1 under `"auto"`.
#' @param x data.frame with `time` and `temperature` columns.
#' @param dist the (matched) distance name, used by `"auto"`.
#' @param sigma_time,sigma_temp,sigma_step only used if `scale = "uncertainty"`.
#' @returns numeric vector of length 2 (names `time` and `temperature`). For
#' `scale = "uncertainty"`, `temperature` is `sigma_temp`, `time` is 1 (the time
#' axis is transformed non-linearly), and the attribute `"uncertainty"` holds
#' the parameters of the transformation.
#' @noRd
resolve_scale <- function(scale = "auto", x, dist = "L1", sigma_time = c(rel = 0.10, abs = 1), sigma_temp = 10, sigma_step = 0.25) {
  if (is.numeric(scale)) {
    stopifnot(length(scale) == 2L, all(is.finite(scale)), all(scale > 0))
    return(stats::setNames(as.numeric(scale), c("time", "temperature")))
  }
  scale <- match.arg(scale, c("auto", "none", "range", "uncertainty"))
  range_of <- function(v) {
    r <- diff(range(v, na.rm = TRUE))
    if (!is.finite(r) || r <= 0) stop("Cannot scale by range: time or temperature is constant.", call. = FALSE)
    r
  }
  if (scale == "auto") {
    shape <- dist %in% c("Hausdorff", "Frechet")
    return(c(time = range_of(x$time),
             temperature = if (shape) range_of(x$temperature) else 1))
  }
  if (scale == "none") {
    return(c(time = 1, temperature = 1))
  }
  if (scale == "uncertainty") {
    stopifnot(is.numeric(sigma_time), length(sigma_time) == 2L, all(is.finite(sigma_time)), all(sigma_time > 0))
    stopifnot(is.numeric(sigma_temp), length(sigma_temp) == 1L, is.finite(sigma_temp), sigma_temp > 0)
    stopifnot(is.numeric(sigma_step), length(sigma_step) == 1L, is.finite(sigma_step), sigma_step > 0)
    if (!is.null(names(sigma_time))) {
      if (!setequal(names(sigma_time), c("rel", "abs"))) stop("`sigma_time` must be named `rel` and `abs`, or unnamed (relative, absolute).", call. = FALSE)
      sigma_time <- sigma_time[c("rel", "abs")]
    }
    s <- c(time = 1, temperature = as.numeric(sigma_temp))
    attr(s, "uncertainty") <- list(rel = unname(sigma_time[1]), abs = unname(sigma_time[2]), step = sigma_step)
    return(s)
  }
  # "range": both axes
  c(time = range_of(x$time), temperature = range_of(x$temperature))
}

#' Paths on a common time grid
#'
#' t-T paths are functions of time, so two paths can be compared at the *same*
#' time. Because HeFTy paths are piecewise linear, the difference of two paths
#' is itself piecewise linear between the vertex times of either path.
#' Evaluating all paths on the union of all vertex times therefore describes
#' the difference exactly, independent of how many (collinear) vertices
#' describe a path, and independent of the time unit.
#'
#' @param x data.frame with `segment`, `time` and `temperature`.
#' @param ids character. Segment ids in the order of the output matrix.
#' @param max_cells integer. Safety limit for the number of paths times grid
#' times (memory).
#' @returns a list with the matrix `M` (one path per row, temperature at the
#' grid times) and the grid times `grid`.
#' @noRd
path_time_grid <- function(x, ids, max_cells = 5e7) {
  seg <- as.character(x$segment)
  L <- split(x[, c("time", "temperature")], seg)[ids]
  if (anyNA(names(L))) stop("Segment ids do not match the path data.", call. = FALSE)
  
  t_start <- vapply(L, function(d) min(d$time), numeric(1))
  t_end <- vapply(L, function(d) max(d$time), numeric(1))
  lo <- max(t_start)
  hi <- min(t_end)
  if (!(lo < hi)) stop("The paths have no common time interval.", call. = FALSE)
  tol <- 1e-9 * max(1, abs(hi - lo))
  if (any(t_start > min(t_start) + tol) || any(t_end < max(t_end) - tol)) {
    warning(
      "Paths do not cover the same time range; distances are computed on the ",
      "common interval [", signif(lo, 6), ", ", signif(hi, 6), "]. ",
      "Use crop_paths() to define the interval explicitly.",
      call. = FALSE
    )
  }
  if (any(vapply(L, function(d) anyDuplicated(d$time) > 0, logical(1)))) {
    stop("Paths with repeated time values (vertical segments) are not supported by dist = \"Time\", \"L1\" or \"L2\".", call. = FALSE)
  }
  
  grid <- sort(unique(c(lo, hi, unlist(lapply(L, function(d) d$time[d$time > lo & d$time < hi])))))
  if (length(L) * length(grid) > max_cells) {
    stop(
      "Too many paths x vertex times (", length(L), " x ", length(grid), ") for a time-parameterized distance. ",
      "Reduce the number of paths or crop them to a smaller time window.",
      call. = FALSE
    )
  }
  
  M <- t(vapply(L, function(d) {
    o <- order(d$time) # approx(ties = "ordered") requires ascending time
    stats::approx(d$time[o], d$temperature[o], xout = grid, ties = "ordered")$y
  }, numeric(length(grid))))
  list(M = M, grid = grid)
}

#' Time-parameterized path dissimilarities
#'
#' The paths are compared at the same time. `"Time"`: the largest temperature
#' difference, \eqn{\max_t |T_A(t) - T_B(t)|} (uniform or L-infinity distance).
#' `"L1"`: the area between the two paths,
#' \eqn{\int |T_A(t) - T_B(t)| dt} (L1 distance). `"L2"`:
#' \eqn{(\int (T_A(t) - T_B(t))^2 dt)^{1/2}}. All three are exact for
#' piecewise-linear paths.
#'
#' @param x data.frame with `segment`, `time` and `temperature`.
#' @param ids character. Segment ids in the order of the output matrix.
#' @param scale_T numeric. Divisor for temperature (default 1).
#' @param which `"Time"`, `"L1"` or `"L2"`.
#' @param normalize logical. For `"L1"` and `"L2"`, divide the integral by
#' the length of the common time interval (L2: before the square root), so that
#' the result is a mean absolute (RMS) temperature difference in degrees C
#' instead of Ma x degrees C (L2: degrees C x Ma^(1/2)).
#' @inheritParams path_time_grid
#' @returns a `dist` object.
#' @noRd
path_dist_time <- function(x, ids, scale_T = 1, which = c("Time", "L1", "L2"), normalize = TRUE,
                           max_cells = NULL, threads = 0L) {
  which <- match.arg(which)
  seg <- as.character(x$segment)
  L <- split(x[, c("time", "temperature")], seg)[ids]
  if (anyNA(names(L))) stop("Segment ids do not match the path data.", call. = FALSE)
  n <- length(L)
  
  t_start <- vapply(L, function(d) min(d$time), numeric(1))
  t_end <- vapply(L, function(d) max(d$time), numeric(1))
  lo <- max(t_start)
  hi <- min(t_end)
  if (!(lo < hi)) stop("The paths have no common time interval.", call. = FALSE)
  tol <- 1e-9 * max(1, abs(hi - lo))
  if (any(t_start > lo + tol) || any(t_end < hi - tol)) {
    warning(
      "Paths do not cover the same time range; distances are computed on the ",
      "common interval [", signif(lo, 6), ", ", signif(hi, 6), "]. ",
      "Use crop_paths() to define the interval explicitly.",
      call. = FALSE
    )
  }
  if (any(vapply(L, function(d) anyDuplicated(d$time) > 0, logical(1)))) {
    stop("Paths with repeated time values (vertical segments) are not supported by dist = \"Time\", \"L1\" or \"L2\".", call. = FALSE)
  }
  
  # concatenated, time-sorted vertices; each pair is evaluated on its own merged vertex times
  L <- lapply(L, function(d) d[order(d$time), , drop = FALSE])
  off <- c(0L, cumsum(vapply(L, nrow, integer(1))))
  tt <- as.numeric(unlist(lapply(L, `[[`, "time"), use.names = FALSE))
  TT <- as.numeric(unlist(lapply(L, `[[`, "temperature"), use.names = FALSE)) / scale_T
  mode <- switch(which, Time = 0L, L1 = 1L, L2 = 2L)
  
  d <- pairwise_dist_ragged_cpp(tt, TT, off, lo, hi, mode, normalize, threads)
  attr(d, "Size") <- n
  attr(d, "Labels") <- NULL
  attr(d, "Diag") <- FALSE
  attr(d, "Upper") <- FALSE
  class(d) <- "dist"
  d
}

#' Subdivide a path to a maximum spacing
#'
#' Inserts equally spaced points on every segment (linear in time and
#' temperature) so that no piece is longer than `max_spacing`, measured as
#' Euclidean length in the units of the matrix (Ma and degrees C).
#' Adds no information; it only removes the dependence of vertex-based
#' distances on the number and placement of the original vertices.
#' @param m two-column matrix (time, temperature).
#' @param max_spacing numeric. Maximum piece length; `NULL`, `NA` or `<= 0`
#' returns `m` unchanged.
#' @noRd
subdivide_xy <- function(m, max_spacing) {
  if (is.null(max_spacing) || is.na(max_spacing) || max_spacing <= 0 || nrow(m) < 2L) return(m)
  n <- nrow(m)
  k <- pmax(1L, as.integer(ceiling(sqrt(diff(m[, 1])^2 + diff(m[, 2])^2) / max_spacing)))
  i <- rep(seq_len(n - 1L), k)
  f <- (sequence(k) - 1L) / rep(k, k)
  rbind(cbind(m[i, 1] + f * (m[i + 1L, 1] - m[i, 1]),
              m[i, 2] + f * (m[i + 1L, 2] - m[i, 2])),
        m[n, 1:2])
}

#' Subdivide and scale the geometry of path lines
#'
#' Paths are first subdivided to `max_spacing` (in original units, Ma and
#' degrees C), then scaled. Affine scaling (per axis) for numeric divisors. For
#' the uncertainty scale (attribute `"uncertainty"` of `s`) the time axis is
#' transformed non-linearly, so every path is subdivided in uncertainty units
#' (`max_spacing` is ignored) and transformed vertex by vertex, which follows
#' the curved image of the straight path segments.
#' @param paths `sf` object with LINESTRING geometries.
#' @param s numeric(2) divisors for time and temperature, see `resolve_scale()`.
#' @param max_spacing numeric. See `subdivide_xy()`.
#' @noRd
scale_path_geometry <- function(paths, s, max_spacing = 0) {
  u <- attr(s, "uncertainty")
  g <- sf::st_geometry(paths)
  if (!is.null(u)) {
    new <- lapply(g, function(l) sf::st_linestring(uncertainty_transform(unclass(l)[, 1:2, drop = FALSE], u$rel, u$abs, s[["temperature"]], u$step)))
  } else {
    if (all(s == 1) && (is.null(max_spacing) || is.na(max_spacing) || max_spacing <= 0)) return(paths)
    new <- lapply(g, function(l) {
      m <- subdivide_xy(unclass(l)[, 1:2, drop = FALSE], max_spacing)
      sf::st_linestring(cbind(m[, 1] / s[[1]], m[, 2] / s[[2]]))
    })
  }
  sf::st_geometry(paths) <- sf::st_sfc(new, crs = sf::st_crs(g))
  paths
}

#' Time axis in units of the age uncertainty
#'
#' With the age uncertainty \eqn{\sigma(t) = \sqrt{a^2 + \rho^2 t^2}} (absolute
#' floor \eqn{a}, relative part \eqn{\rho}), the time axis in units of the local
#' uncertainty is \eqn{u(t) = \int_0^t dt'/\sigma(t') = \mathrm{asinh}(\rho t / a) / \rho}.
#' It is \eqn{t/a} for young ages and logarithmic for old ages.
#' @noRd
uncertainty_time <- function(t, rel, abs) asinh(rel * t / abs) / rel

#' Subdivide a path and express it in units of the uncertainties
#'
#' @param m two-column matrix (time, temperature) of a path.
#' @param step numeric. Maximum length of a subdivided piece, in units of the
#' uncertainty.
#' @returns two-column matrix (time in uncertainty units, temperature in units of
#' `sigma_T`).
#' @noRd
uncertainty_transform <- function(m, rel, abs, sigma_T, step) {
  t <- m[, 1]
  T <- m[, 2]
  n <- length(t)
  if (n < 2L) return(cbind(uncertainty_time(t, rel, abs), T / sigma_T))
  uu <- uncertainty_time(t, rel, abs)
  TT <- T / sigma_T
  k <- pmax(1L, as.integer(ceiling(sqrt(diff(uu)^2 + diff(TT)^2) / step)))
  i <- rep(seq_len(n - 1L), k)
  f <- (sequence(k) - 1L) / rep(k, k)
  ts <- c(t[i] + f * (t[i + 1L] - t[i]), t[n])
  Ts <- c(T[i] + f * (T[i + 1L] - T[i]), T[n])
  cbind(uncertainty_time(ts, rel, abs), Ts / sigma_T)
}