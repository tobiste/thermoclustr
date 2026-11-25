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
#' @param disagg integer. Disaggregation factor (default `1`, none). Every cell is
#' split into `disagg` x `disagg` cells and the density is interpolated
#' bilinearly between the cell centers, as in
#' `terra::disagg(x, fact, method = "bilinear")`. Only affects the look of the
#' raster: no information is added. For an exact density at a higher
#' resolution, increase `n_time` and `n_temp` instead.
#' @param smooth integer. Width of the moving window (in cells of the grid after
#' disaggregation) used to smooth the density, as `w` in `terra::focal()`.
#' Must be odd; `1` (default) means no smoothing. A vector of two values sets
#' the window in time and in temperature direction, respectively. At the grid
#' margin the window is reduced and the weights renormalized.
#' @param smooth_fun `"gaussian"` (default) weights the cells in the window by a
#' Gaussian kernel with a standard deviation of `smooth / 4` cells (i.e., the
#' window reaches out to about two standard deviations), `"mean"` uses the
#' unweighted mean (a box filter), as `fun = "mean"` in `terra::focal()`.
#' @param clip logical. If `TRUE`, the grid is clipped along the polygon that
#' envelopes all input paths, i.e., the area between the lowest and the highest
#' temperature of any path at each time. All cells outside that polygon get
#' `NA` instead of a density (and are dropped by [plot_path_density_grid()]).
#' A cell is kept if it intersects the polygon, so no cell that a path passes
#' through is ever removed. Because the density is exactly zero wherever no path
#' is, clipping only changes cells that are empty: it separates empty cells
#' *inside* the envelope (density `0`) from those *outside* of it (`NA`), which
#' is visible when empty cells are shown (`zero = TRUE` in
#' [plot_path_density_grid()]). Smoothing (`disagg`, `smooth`) is applied
#' *before* clipping: it spreads density beyond the paths, and `clip` removes
#' the part that falls outside of the envelope. Default is `FALSE`.
#'
#' @details
#' The order of operations is: exact occupancy density, then disaggregation
#' (`disagg`), then smoothing (`smooth`), then clipping (`clip`). After
#' disaggregation or smoothing, the density is no longer an exact occupancy:
#' neighbouring cells and time columns are mixed, so that a path no longer adds
#' its weight to a single cell per time column, and cells that no path passes
#' through can have a density above zero. `cdensity` and `ndensity` are
#' recomputed from the smoothed density.
#'
#' @returns a `data.frame` with one row per grid cell and the columns `time` and
#' `temperature` (cell centers), `density` (weighted fraction of paths in the
#' cell, summed over paths, per time column), `ndensity` (`density`
#' divided by its maximum), and `cdensity` (`density` divided by the maximum of
#' the same time column). The grid edges are attached as the attributes
#' `time_edges` and `temp_edges`. If `clip = TRUE`, the attribute `envelope`
#' is a `data.frame` with the lowest (`temp_min`) and highest (`temp_max`)
#' temperature of all paths within each time column of the grid, which
#' defines the clipping polygon at the resolution of the grid.
#'
#' @export
#'
#' @examples
#' data(tT_paths)
#' dens <- path_density_grid(tT_paths, weights = "GOF", n_time = 50, n_temp = 50)
#' head(dens)
#' plot_path_density_grid(dens)
path_density_grid <- function(x, weights = "none", n_time = 100L, n_temp = 100L,
                              time_range = NULL, temp_range = NULL,
                              disagg = 1L, smooth = 1L, smooth_fun = c("gaussian", "mean"),
                              clip = FALSE) {
  if (inherits(x, "HeFTy")) x <- x$paths
  stopifnot(is.data.frame(x), all(c("time", "temperature", "segment") %in% names(x)))
  n_time <- as.integer(n_time)
  n_temp <- as.integer(n_temp)
  stopifnot(n_time >= 1L, n_temp >= 1L)
  smooth_fun <- match.arg(smooth_fun)
  disagg <- as.integer(disagg)
  stopifnot(length(disagg) == 1L, !is.na(disagg), disagg >= 1L)
  win <- check_window(smooth)
  
  seg <- as.character(x$segment)
  ids <- unique(seg)
  L <- split(x[, c("time", "temperature")], factor(seg, levels = ids))
  
  w <- unname(resolve_path_weights(x, weights, ids))
  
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
  
  # optional: refine the grid by bilinear interpolation (terra::disagg)
  if (disagg > 1L) {
    mid <- function(e) (e[-1L] + e[-length(e)]) / 2
    t_new <- seq(t_edges[1L], t_edges[length(t_edges)], length.out = n_time * disagg + 1L)
    T_new <- seq(T_edges[1L], T_edges[length(T_edges)], length.out = n_temp * disagg + 1L)
    dens <- interp_matrix(dens, mid(T_edges), mid(T_new), mid(t_edges), mid(t_new))
    t_edges <- t_new
    T_edges <- T_new
    n_time <- n_time * disagg
    n_temp <- n_temp * disagg
  }
  # optional: moving-window smoothing (terra::focal)
  if (any(win > 1L)) dens <- focal_smooth(dens, w_time = win[1L], w_temp = win[2L], fun = smooth_fun)
  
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
  
  if (isTRUE(clip)) {
    env <- path_column_range(L, t_edges)
    inside <- rep(env$temp_min, each = n_temp) <= rep(T_edges[-1L], times = n_time) &
      rep(env$temp_max, each = n_temp) >= rep(T_edges[-length(T_edges)], times = n_time)
    inside[is.na(inside)] <- FALSE # time columns that no path reaches
    res[!inside, c("density", "ndensity", "cdensity")] <- NA_real_
    attr(res, "envelope") <- env
  }
  
  attr(res, "smoothing") <- list(disagg = disagg, smooth = win, smooth_fun = smooth_fun)
  attr(res, "time_edges") <- t_edges
  attr(res, "temp_edges") <- T_edges
  class(res) <- c("tTdensity", class(res))
  res
}

# Lowest and highest temperature of all paths within each time column of a grid.
# Exact for piecewise-linear paths: within a column, a path is extreme at its own
# vertices or at the column edges, so only these points are evaluated. The union
# of the vertical intervals [min, max] over a column is connected, so a cell
# intersects the envelope polygon iff it overlaps [temp_min, temp_max].
path_column_range <- function(L, t_edges) {
  nc <- length(t_edges) - 1L
  cols <- vector("list", length(L))
  vals <- vector("list", length(L))
  for (p in seq_along(L)) {
    d <- L[[p]]
    d <- d[order(d$time), , drop = FALSE]
    if (nrow(d) < 2L) next
    # path vertices inside the grid
    cv <- findInterval(d$time, t_edges, rightmost.closed = TRUE)
    okv <- d$time >= t_edges[1L] & d$time <= t_edges[nc + 1L]
    # path interpolated at the column edges it crosses; each edge belongs to the
    # column on its left (k - 1) and on its right (k)
    k <- which(t_edges >= min(d$time) & t_edges <= max(d$time))
    ve <- if (length(k)) stats::approx(d$time, d$temperature, xout = t_edges[k], ties = "ordered")$y else numeric(0)
    cc <- c(cv[okv], k - 1L, k)
    vv <- c(d$temperature[okv], ve, ve)
    keep <- cc >= 1L & cc <= nc
    cols[[p]] <- cc[keep]
    vals[[p]] <- vv[keep]
  }
  cols <- factor(unlist(cols, use.names = FALSE), levels = seq_len(nc))
  vals <- unlist(vals, use.names = FALSE)
  t_mid <- (t_edges[-1L] + t_edges[-length(t_edges)]) / 2
  data.frame(
    time = t_mid,
    temp_min = as.vector(tapply(vals, cols, min)),
    temp_max = as.vector(tapply(vals, cols, max))
  )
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
#' @param clip logical. Clip the grid along the polygon enveloping all paths
#' (see [path_density_grid()]). Cells outside the polygon are never drawn. This
#' is only visible with `zero = TRUE`, as empty cells are not drawn otherwise.
#' If `x` is already a density grid, it must have been computed with
#' `clip = TRUE`.
#' @param ... further arguments passed to [path_density_grid()] if `x` is not
#' already a density grid.
#'
#' @returns a `ggplot` object.
#' @export
#' @importFrom ggplot2 ggplot aes geom_tile labs
#' @examples
#' data(tT_paths)
#' plot_path_density_grid(tT_paths, weights = "GOF")
#'
#' # show empty cells, but only within the envelope of the paths
#' plot_path_density_grid(tT_paths, weights = "GOF", zero = TRUE, clip = TRUE)
#' 
#' plot_path_density_grid(tT_paths, weights = "GOF", zero = TRUE, clip = TRUE)
plot_path_density_grid <- function(x, normalize = c("column", "global"), zero = FALSE, clip = FALSE, ...) {
  normalize <- match.arg(normalize)
  if (!inherits(x, "tTdensity")) {
    x <- path_density_grid(x, clip = clip, ...)
  } else if (isTRUE(clip) && is.null(attr(x, "envelope"))) {
    warning("`x` was not computed with `clip = TRUE`; recompute it with `path_density_grid(..., clip = TRUE)`.", call. = FALSE)
  }
  d <- as.data.frame(x)
  d$fill <- if (normalize == "column") d$cdensity else d$ndensity
  d <- d[!is.na(d$density), , drop = FALSE] # cells clipped away
  if (!zero) d <- d[d$density > 0, , drop = FALSE]
  ggplot2::ggplot(d, ggplot2::aes(x = .data$time, y = .data$temperature, fill = .data$fill)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_viridis_c(name = "Relative\ndensity", limits = c(0, 1)) +
    ggplot2::labs(x = "Time (Ma)", y = "Temperature (\u00b0C)")
}

# validate the focal window: one or two odd positive integers -> c(time, temp)
check_window <- function(smooth) {
  stopifnot(is.numeric(smooth), length(smooth) %in% 1:2, !anyNA(smooth))
  w <- rep_len(as.integer(smooth), 2L)
  if (any(w < 1L | w %% 2L == 0L)) {
    stop("`smooth` must be one or two odd, positive integers (window width in cells, as `w` in terra::focal()).", call. = FALSE)
  }
  w
}

# bilinear interpolation of a matrix (rows: y, columns: x) from the cell centers
# (y0, x0) to new cell centers (y1, x1); constant extrapolation at the margins
interp_matrix <- function(M, y0, y1, x0, x1) {
  lin <- function(x, v, xout) if (length(x) == 1L) rep(v, length(xout)) else stats::approx(x, v, xout = xout, rule = 2L)$y
  M1 <- t(apply(M, 1L, function(r) lin(x0, r, x1)))
  dim(M1) <- c(nrow(M), length(x1))
  M2 <- apply(M1, 2L, function(cc) lin(y0, cc, y1))
  dim(M2) <- c(length(y1), length(x1))
  M2
}

# moving-window smoothing of a matrix (rows: temperature, columns: time) with a
# separable kernel; weights are renormalized where the window leaves the grid
focal_smooth <- function(M, w_time, w_temp, fun = c("gaussian", "mean")) {
  fun <- match.arg(fun)
  kern <- function(w) {
    if (w == 1L) return(1)
    o <- seq.int(-(w - 1L) / 2L, (w - 1L) / 2L)
    if (fun == "mean") rep(1, w) else exp(-o^2 / (2 * (w / 4)^2))
  }
  conv <- function(A, k, dim) {
    r <- (length(k) - 1L) / 2L
    n <- dim(A)[dim]
    out <- A * 0
    for (o in seq.int(-r, r)) {
      dst <- seq_len(n)
      src <- dst + o
      ok <- src >= 1L & src <= n
      if (dim == 1L) {
        out[dst[ok], ] <- out[dst[ok], ] + k[o + r + 1L] * A[src[ok], , drop = FALSE]
      } else {
        out[, dst[ok]] <- out[, dst[ok]] + k[o + r + 1L] * A[, src[ok], drop = FALSE]
      }
    }
    out
  }
  kt <- kern(w_time)
  kT <- kern(w_temp)
  num <- conv(conv(M, kt, 2L), kT, 1L)
  one <- M * 0 + 1
  den <- conv(conv(one, kt, 2L), kT, 1L)
  num / den
}