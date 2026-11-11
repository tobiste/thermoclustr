#' Resolve the axis scaling used for path distances
#'
#' @param scale `"none"` (default; raw time in Ma and temperature in degrees C),
#' `"range"` (each axis is divided by its range in `x`), or a numeric vector of
#' length 2 giving the divisors for time and temperature, e.g. the ranges of the
#' constraint boxes (`c(400, 250)`).
#' @param x data.frame with `time` and `temperature` columns.
#' @returns numeric vector of length 2 (names `time` and `temperature`).
#' @noRd
resolve_scale <- function(scale = "none", x) {
  if (is.numeric(scale)) {
    stopifnot(length(scale) == 2L, all(is.finite(scale)), all(scale > 0))
    return(stats::setNames(as.numeric(scale), c("time", "temperature")))
  }
  scale <- match.arg(scale, c("none", "range"))
  if (scale == "none") {
    return(c(time = 1, temperature = 1))
  }
  r <- c(
    time = diff(range(x$time, na.rm = TRUE)),
    temperature = diff(range(x$temperature, na.rm = TRUE))
  )
  if (any(r <= 0)) stop("Cannot scale by range: time or temperature is constant.", call. = FALSE)
  r
}

#' Time-parameterized path dissimilarity
#'
#' t-T paths are functions of time, so two paths can be compared at the *same*
#' time: the dissimilarity is the largest temperature difference at any time,
#' \eqn{\max_t |T_A(t) - T_B(t)|}. Because HeFTy paths are piecewise linear, the
#' difference of two paths is itself piecewise linear and its maximum is reached
#' at a vertex of either path. Evaluating all paths on the union of all vertex
#' times therefore gives the exact value, independent of how many (collinear)
#' vertices describe a path, and independent of the time unit.
#'
#' @param x data.frame with `segment`, `time` and `temperature`.
#' @param ids character. Segment ids in the order of the output matrix.
#' @param scale_T numeric. Divisor for temperature (default 1).
#' @param max_cells integer. Safety limit for the number of paths times grid
#' times (memory).
#' @returns a `dist` object.
#' @noRd
path_dist_time <- function(x, ids, scale_T = 1, max_cells = 5e7) {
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
    stop("Paths with repeated time values (vertical segments) are not supported by dist = \"Time\".", call. = FALSE)
  }

  grid <- sort(unique(c(lo, hi, unlist(lapply(L, function(d) d$time[d$time > lo & d$time < hi])))))
  if (length(L) * length(grid) > max_cells) {
    stop(
      "Too many paths x vertex times (", length(L), " x ", length(grid), ") for dist = \"Time\". ",
      "Reduce the number of paths or crop them to a smaller time window.",
      call. = FALSE
    )
  }

  M <- t(vapply(L, function(d) {
    o <- order(d$time) # approx(ties = "ordered") requires ascending time
    stats::approx(d$time[o], d$temperature[o], xout = grid, ties = "ordered")$y
  }, numeric(length(grid))))
  stats::dist(M / scale_T, method = "maximum")
}

#' Scale the geometry of path lines (affine, per axis)
#' @param paths `sf` object with LINESTRING geometries.
#' @param s numeric(2) divisors for time and temperature.
#' @noRd
scale_path_geometry <- function(paths, s) {
  if (all(s == 1)) return(paths)
  sf::st_geometry(paths) <- sf::st_geometry(paths) * diag(1 / s)
  paths
}
