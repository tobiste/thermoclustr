#' Exact occupancy density of t-T paths on a regular grid
#'
#' Counts how much of the time axis each path spends in each cell of a regular
#' time-temperature grid. Every path segment is split exactly at the grid
#' boundaries (no interpolation of points, no kernel, no bandwidth), and the
#' time the path spends in each cell is added to that cell. Within every time
#' column, each path therefore contributes a total weight equal to its own
#' weight, independent of the number of vertices describing it, of how steeply it
#' runs, or of the grid resolution. The density in a cell is the weighted
#' fraction of paths (per unit time) that pass through that cell, i.e. it is
#' non-zero only where at least one path actually is.
#'
#' @inheritParams path_envelope
#' @param n_time,n_temp integer. Number of grid cells in time and temperature
#' direction.
#' @param time_range,temp_range numeric vectors of length 2 with the extent of
#' the grid. Default to the ranges of the data. Paths are clipped to the grid.
#'
#' @returns a `data.frame` with one row per grid cell and the columns `time` and
#' `temperature` (cell centers), `density` (weighted fraction of paths in the
#' cell, summed over paths, per time column), and `ndensity` (`density`
#' divided by its maximum). The grid edges are attached as the attributes
#' `time_edges` and `temp_edges`.
#'
#' @export
#'
#' @examples
#' data(tT_paths)
#' dens <- path_density_grid(tT_paths, weights = "GOF", n_time = 50, n_temp = 50)
#' head(dens)
#' plot_path_density_grid(dens)
path_density_grid <- function(x, weights = "none", n_time = 100L, n_temp = 100L,
                              time_range = NULL, temp_range = NULL) {
  if (inherits(x, "HeFTy")) x <- x$paths
  stopifnot(is.data.frame(x), all(c("time", "temperature", "segment") %in% names(x)))
  n_time <- as.integer(n_time)
  n_temp <- as.integer(n_temp)
  stopifnot(n_time >= 1L, n_temp >= 1L)
  
  seg <- as.character(x$segment)
  ids <- unique(seg)
  L <- split(x[, c("time", "temperature")], factor(seg, levels = ids))
  
  if (is.character(weights)) {
    weights <- match.arg(weights, c("none", "GOF"))
    if (weights == "none") {
      w <- rep(1, length(ids))
    } else {
      stopifnot("Comp_GOF" %in% names(x))
      w <- as.numeric(tapply(x$Comp_GOF, factor(seg, levels = ids), function(v) v[1]))
    }
  } else {
    stopifnot(is.numeric(weights), all(weights >= 0))
    if (!is.null(names(weights))) {
      stopifnot(all(ids %in% names(weights)))
      w <- as.numeric(weights[ids])
    } else {
      stopifnot(length(weights) == length(ids))
      w <- as.numeric(weights)
    }
  }
  
  if (is.null(time_range)) time_range <- range(x$time, na.rm = TRUE)
  if (is.null(temp_range)) temp_range <- range(x$temperature, na.rm = TRUE)
  t_edges <- seq(min(time_range), max(time_range), length.out = n_time + 1L)
  T_edges <- seq(min(temp_range), max(temp_range), length.out = n_temp + 1L)
  
  idx <- vector("list", 0L)
  val <- vector("list", 0L)
  k <- 0L
  
  for (p in seq_along(L)) {
    d <- L[[p]]
    d <- d[order(d$time), , drop = FALSE]
    nv <- nrow(d)
    if (nv < 2L) next
    ta <- d$time[-nv]; tb <- d$time[-1L]
    Ta <- d$temperature[-nv]; Tb <- d$temperature[-1L]
    for (s in seq_along(ta)) {
      if (!(tb[s] > ta[s])) next # zero-length (vertical) segments have no duration
      slope <- (Tb[s] - Ta[s]) / (tb[s] - ta[s])
      brk <- c(ta[s], tb[s], t_edges[t_edges > ta[s] & t_edges < tb[s]])
      if (slope != 0) {
        lo <- min(Ta[s], Tb[s]); hi <- max(Ta[s], Tb[s])
        e <- T_edges[T_edges > lo & T_edges < hi]
        if (length(e)) brk <- c(brk, ta[s] + (e - Ta[s]) / slope)
      }
      brk <- sort(unique(brk))
      tm <- (brk[-1L] + brk[-length(brk)]) / 2
      dt <- diff(brk)
      Tm <- Ta[s] + slope * (tm - ta[s])
      col <- findInterval(tm, t_edges, rightmost.closed = TRUE)
      row <- findInterval(Tm, T_edges, rightmost.closed = TRUE)
      ok <- col >= 1L & col <= n_time & row >= 1L & row <= n_temp
      if (!any(ok)) next
      k <- k + 1L
      idx[[k]] <- (col[ok] - 1L) * n_temp + row[ok]
      val[[k]] <- w[p] * dt[ok]
    }
  }
  
  acc <- numeric(n_time * n_temp)
  if (k > 0L) {
    idx <- unlist(idx, use.names = FALSE)
    val <- unlist(val, use.names = FALSE)
    s <- rowsum(val, idx)
    acc[as.integer(rownames(s))] <- s[, 1L]
  }
  
  # time spent per column -> fraction of the column's duration
  dens <- matrix(acc, nrow = n_temp, ncol = n_time) / rep(diff(t_edges), each = n_temp)
  
  t_mid <- (t_edges[-1L] + t_edges[-length(t_edges)]) / 2
  T_mid <- (T_edges[-1L] + T_edges[-length(T_edges)]) / 2
  res <- data.frame(
    time = rep(t_mid, each = n_temp),
    temperature = rep(T_mid, times = n_time),
    density = as.vector(dens)
  )
  res$ndensity <- if (max(res$density) > 0) res$density / max(res$density) else res$density
  cmax <- apply(dens, 2, max)
  cmax[cmax == 0] <- 1
  res$cdensity <- as.vector(sweep(dens, 2, cmax, "/"))
  attr(res, "time_edges") <- t_edges
  attr(res, "temp_edges") <- T_edges
  class(res) <- c("tTdensity", class(res))
  res
}

#' Plot the occupancy density of t-T paths
#'
#' @param x output of [path_density_grid()] (or anything that is accepted by it,
#' which is then calculated with default settings).
#' @param normalize `"column"` (default) colors each cell by its density relative
#' to the densest cell of the same time (`cdensity`), `"global"` relative to
#' the densest cell overall (`ndensity`).
#' @param zero logical. Show cells that no path passes through? Default `FALSE`
#' leaves them empty (transparent).
#' @param ... further arguments passed to [path_density_grid()] if `x` is not
#' already a density grid.
#'
#' @returns a `ggplot` object.
#' @export
#' @importFrom ggplot2 ggplot aes geom_tile labs
#' @examples
#' data(tT_paths)
#' plot_path_density_grid(tT_paths, weights = "GOF")
plot_path_density_grid <- function(x, normalize = c("column", "global"), zero = FALSE, ...) {
  time <- temperature <- fill <- NULL
  normalize <- match.arg(normalize)
  if (!inherits(x, "tTdensity")) x <- path_density_grid(x, ...)
  d <- as.data.frame(x)
  d$fill <- if (normalize == "column") d$cdensity else d$ndensity
  if (!zero) d <- d[d$density > 0, , drop = FALSE]
  ggplot2::ggplot(d, ggplot2::aes(x = time, y = temperature, fill = fill)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_viridis_c(name = "Relative\ndensity", limits = c(0, 1)) +
    ggplot2::labs(x = "Time (Ma)", y = "Temperature (\u00b0C)")
}
