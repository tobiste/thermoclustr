#' Weighted temperature envelopes of t-T paths on a common time grid
#'
#' Evaluates every path at the same, regularly spaced times (exact linear
#' interpolation of the piecewise-linear paths) and summarizes the temperatures
#' across paths at each time. Each path contributes once per time step, with its
#' own weight, regardless of how many vertices describe it. This differs from
#' [path_statistics()], which pools the *vertices* falling into time bins, so
#' that paths (or path sections) with more vertices carry more weight.
#'
#' @param x either an object of class `"HeFTy"` (output of [read_hefty()]) or a
#' `data.frame` containing the `time`, `temperature`, and `segment` columns of
#' the modeled paths (and `Comp_GOF` if `weights = "GOF"`).
#' @param weights `"none"` (default; all paths have the same weight), `"GOF"`
#' (the goodness-of-fit `Comp_GOF` of each path), or a numeric vector with one
#' weight per path (named by segment, or in order of first appearance).
#' @param by optional `data.frame` with columns `segment` and `cluster` (e.g.,
#' the output of [cluster_paths()]). If provided, the envelope is calculated
#' separately for each cluster.
#' @param n integer. Number of equally spaced time steps.
#' @param time_range numeric vector of length 2. The time interval. Defaults to
#' the interval covered by all paths.
#' @param probs numeric. Probabilities of the weighted temperature quantiles.
#'
#' @returns a `data.frame` with the columns `time`, `n` (number of paths
#' covering that time), `temp_mean`, `temp_sd`, and one column `temp_q<p>` for
#' each probability (in percent), e.g. `temp_q5`, `temp_q50`, `temp_q95`. If
#' `by` is given, there is an additional column `cluster`.
#'
#' @importFrom Hmisc wtd.quantile wtd.var
#' @export
#'
#' @examples
#' data(tT_paths)
#' env <- path_envelope(tT_paths, weights = "GOF")
#' head(env)
#'
#' # per cluster
#' pd <- path_diss(subset(tT_paths$paths, Comp_GOF >= 0.4))
#' cl <- cluster_paths(pd, k = 3)
#' env_cl <- path_envelope(subset(tT_paths$paths, Comp_GOF >= 0.4), by = cl)
#' head(env_cl)
path_envelope <- function(x, weights = "none", by = NULL, n = 200L, time_range = NULL, probs = c(0.05, 0.5, 0.95)) {
  if (inherits(x, "HeFTy")) x <- x$paths
  stopifnot(is.data.frame(x), all(c("time", "temperature", "segment") %in% names(x)))
  stopifnot(n >= 2, all(probs >= 0 & probs <= 1))
  
  seg <- as.character(x$segment)
  ids <- unique(seg)
  L <- split(x[, c("time", "temperature")], factor(seg, levels = ids))
  
  # --- weights, one per path
  if (is.character(weights)) {
    weights <- match.arg(weights, c("none", "GOF"))
    if (weights == "none") {
      w <- stats::setNames(rep(1, length(ids)), ids)
    } else {
      stopifnot("Comp_GOF" %in% names(x))
      w <- tapply(x$Comp_GOF, factor(seg, levels = ids), function(v) v[1])
      w <- stats::setNames(as.numeric(w), ids)
    }
  } else {
    stopifnot(is.numeric(weights), all(weights >= 0))
    if (!is.null(names(weights))) {
      stopifnot(all(ids %in% names(weights)))
      w <- weights[ids]
    } else {
      stopifnot(length(weights) == length(ids))
      w <- stats::setNames(weights, ids)
    }
  }
  
  # --- common time grid
  if (is.null(time_range)) {
    lo <- max(vapply(L, function(d) min(d$time), numeric(1)))
    hi <- min(vapply(L, function(d) max(d$time), numeric(1)))
  } else {
    stopifnot(length(time_range) == 2L)
    lo <- min(time_range)
    hi <- max(time_range)
  }
  if (!(lo < hi)) stop("The paths have no common time interval; set `time_range`.", call. = FALSE)
  grid <- seq(lo, hi, length.out = n)
  
  M <- t(vapply(L, function(d) {
    o <- order(d$time)
    stats::approx(d$time[o], d$temperature[o], xout = grid, ties = "ordered")$y
  }, numeric(length(grid))))
  rownames(M) <- ids
  
  # --- groups
  if (is.null(by)) {
    groups <- list(all = ids)
  } else {
    stopifnot(is.data.frame(by), all(c("segment", "cluster") %in% names(by)))
    by$segment <- as.character(by$segment)
    by <- by[by$segment %in% ids, , drop = FALSE]
    groups <- split(by$segment, as.character(by$cluster))
  }
  
  qnames <- paste0("temp_q", format(100 * probs, trim = TRUE, scientific = FALSE))
  
  summarise_group <- function(members) {
    Mg <- M[members, , drop = FALSE]
    wg <- w[members]
    out <- lapply(seq_along(grid), function(j) {
      ok <- !is.na(Mg[, j]) & wg > 0
      v <- Mg[ok, j]
      ww <- wg[ok]
      if (length(v) == 0L) return(c(n = 0, temp_mean = NA, temp_sd = NA, stats::setNames(rep(NA_real_, length(probs)), qnames)))
      q <- if (length(v) == 1L) rep(v, length(probs)) else Hmisc::wtd.quantile(v, ww, probs = probs, normwt = FALSE, na.rm = TRUE)
      mu <- sum(ww * v) / sum(ww)
      sdv <- if (length(v) > 1L) sqrt(Hmisc::wtd.var(v, ww, na.rm = TRUE)) else 0
      c(n = length(v), temp_mean = mu, temp_sd = sdv, stats::setNames(as.numeric(q), qnames))
    })
    res <- as.data.frame(do.call(rbind, out))
    cbind(time = grid, res)
  }
  
  res <- lapply(groups, summarise_group)
  if (is.null(by)) {
    res <- res[[1]]
  } else {
    res <- do.call(rbind, Map(function(d, nm) cbind(cluster = nm, d), res, names(res)))
    rownames(res) <- NULL
  }
  if ("temp_q50" %in% names(res)) res$temp_median <- res$temp_q50
  res
}
