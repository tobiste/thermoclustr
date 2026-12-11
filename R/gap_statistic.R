# Cluster labels 1..k of a dist object, without converting it to a matrix
cluster_dist_labels <- function(d, k, method) {
  lab <- switch(method,
                hclust = path_hcut(d, k = k, FUN = stats::hclust)$cluster,
                pam = cluster::pam(d, k = k)$clustering
  )
  as.integer(lab)
}

# log of the pooled within-cluster dispersion for k clusters (k = 1: one cluster)
gap_logW <- function(d, n, k, method) {
  lab <- if (k == 1L) rep(1L, n) else cluster_dist_labels(d, k, method)
  W <- within_dispersion_cpp(d, n, lab, k)
  log(max(W, .Machine$double.eps))
}

#' Random reference paths inside the constraint boxes
#'
#' Generates `n_paths` random paths whose temperatures at `n_vertices` common
#' times are drawn uniformly from the temperature range of the constraint box
#' that covers each time. This is a simple null model for [gap_statistic()]: it
#' ignores the thermal model and the GOF of HeFTy fits, so a more realistic
#' reference (for example the McDannell et al., 2021, procedure) can be supplied
#' through `reference_fun` instead.
#'
#' @param constraints `data.frame` of constraint boxes with columns `min_time`,
#' `max_time`, `min_temp` and `max_temp` (`$constraints` of [read_hefty()]).
#' @param n_paths integer. Number of reference paths.
#' @param n_vertices integer. Number of common vertex times per path.
#'
#' @returns a `data.frame` in the format of `$paths` of [read_hefty()] (columns
#' `segment`, `time`, `temperature`, `Fit`, `Comp_GOF`).
#' @noRd
box_reference_paths <- function(constraints, n_paths, n_vertices = 50L) {
  stopifnot(all(c("min_time", "max_time", "min_temp", "max_temp") %in% names(constraints)))
  tt <- seq(min(constraints$min_time), max(constraints$max_time), length.out = n_vertices)
  # box for each vertex time: a random box among those covering the time,
  # otherwise the box nearest in time
  box <- vapply(tt, function(t) {
    cov <- which(constraints$min_time <= t & constraints$max_time >= t)
    if (length(cov) == 0L) {
      dist_t <- pmin(abs(constraints$min_time - t), abs(constraints$max_time - t))
      cov <- which(dist_t == min(dist_t))
    }
    if (length(cov) == 1L) cov else sample(cov, 1L)
  }, integer(1))
  nb <- rep(box, times = n_paths)
  temp <- stats::runif(length(nb),
                       min = constraints$min_temp[nb],
                       max = constraints$max_temp[nb])
  data.frame(
    segment = rep(paste0("ref", seq_len(n_paths)), each = n_vertices),
    time = rep(tt, times = n_paths),
    temperature = temp,
    Fit = "Acceptable",
    Comp_GOF = 1
  )
}

#' Gap statistic for the number of path clusters
#'
#' Estimates the number of clusters with the gap statistic of Tibshirani,
#' Walther & Hastie (2001). For each number of clusters `k`, the pooled
#' within-cluster dispersion of the observed paths is compared with its
#' expectation under a reference distribution of paths without cluster
#' structure. The gap is `E*[log W_k] - log W_k`, and the chosen number of
#' clusters is the smallest `k` for which
#' `gap(k) >= gap(k + 1) - s(k + 1)`. Unlike the average silhouette width, the
#' gap statistic can return `k = 1`, i.e. no clusters.
#'
#' Dispersion is computed directly from the lower triangle of the `dist` object
#' (C++), so the n x n matrix is never built and the function works with large
#' numbers of paths. Each reference data set must be clustered `k.max` times, so
#' the cost is `B * k.max` clusterings of the reference distances.
#'
#' The reference matters more than the statistic. The default reference
#' (`box_reference_paths()`) is a crude null: it uses uniform temperatures inside
#' the constraint boxes and no thermal model. Supply `reference_fun` with a
#' better null (for example the Monte Carlo procedure of McDannell et al., 2021),
#' and report the result against that null.
#'
#' @param x object of class `"tTdiss"` (output of [path_diss()]).
#' @param k.max integer. Largest number of clusters tested (`k = 1, ..., k.max`).
#' @param B integer. Number of reference data sets.
#' @param method character. Clustering method, `"hclust"` (complete linkage
#' through [cluster_paths()] conventions) or `"pam"`.
#' @param constraints `data.frame` of constraint boxes (`$constraints` of
#' [read_hefty()]); used by the default reference. Ignored if `reference_fun`
#' is given.
#' @param reference_fun optional function `function(b)` that returns a
#' `"tTdiss"` object with `n` paths, computed with the same distance metric and
#' scale as `x`, for reference draw `b`.
#' @param n_vertices integer. Vertices per reference path (default reference only).
#' @param seed optional integer, passed to [set.seed()].
#'
#' @returns a list with class `"tTgap"`:
#' \describe{
#' \item{`k`}{selected number of clusters (1 = no clusters; if the rule was not
#' satisfied, `k.max` is returned as an upper bound)}
#' \item{`recommended_k`}{the recommended number of clusters, or `NA` if no
#' recommendation can be made (status `"upper_bound"` or `"untested"`)}
#' \item{`status`}{one of `"selected"`, `"no_clusters"`, `"upper_bound"` or
#' `"untested"`}
#' \item{`recommendation`}{text stating the recommendation or the reason none is
#' given}
#' \item{`gap`}{`data.frame` with `k`, `logW` (observed), `logW_ref` (mean
#' reference), `gap`, and `s` (the standard error used in the rule)}
#' }
#'
#' @references Tibshirani, R., Walther, G. & Hastie, T., 2001, Estimating the
#' number of clusters in a data set via the gap statistic: Journal of the Royal
#' Statistical Society, Series B, v. 63, p. 411-423.
#' 
#' @seealso [plot.tTgap()]; [path_nbclust()]
#'
#' @export
#'
#' @examples
#' \donttest{
#' data(tT_paths)
#' pd <- path_diss(tT_paths$paths, dist = "L1")
#' gap_statistic(pd, k.max = 5, B = 5, constraints = tT_paths$constraints, seed = 1)
#' }
gap_statistic <- function(x, k.max = 10L, B = 20L, method = c("hclust", "pam"),
                          constraints = NULL, reference_fun = NULL,
                          n_vertices = 50L, seed = NULL) {
  stopifnot(inherits(x, "tTdiss"))
  method <- match.arg(method)
  d <- x$diss
  n <- attr(d, "Size")
  k.max <- as.integer(k.max)
  B <- as.integer(B)
  stopifnot(k.max >= 1L, B >= 1L, k.max < n)
  
  if (is.null(reference_fun)) {
    if (is.null(constraints)) {
      stop("Supply `constraints` (from read_hefty()) or a `reference_fun`.", call. = FALSE)
    }
    reference_fun <- function(b) {
      rp <- box_reference_paths(constraints, n_paths = n, n_vertices = n_vertices)
      path_diss(rp, dist = x$dist, scale = x$scale)
    }
  }
  if (!is.null(seed)) set.seed(seed)
  
  logW_obs <- vapply(seq_len(k.max), function(k) gap_logW(d, n, k, method), numeric(1))
  
  logW_ref <- matrix(NA_real_, nrow = B, ncol = k.max)
  for (b in seq_len(B)) {
    rd <- reference_fun(b)
    if (!inherits(rd, "tTdiss") || attr(rd$diss, "Size") != n) {
      stop("`reference_fun` must return a tTdiss object with ", n, " paths.", call. = FALSE)
    }
    for (k in seq_len(k.max)) {
      logW_ref[b, k] <- gap_logW(rd$diss, n, k, method)
    }
  }
  
  ref_mean <- colMeans(logW_ref)
  gap <- ref_mean - logW_obs
  s <- apply(logW_ref, 2, stats::sd) * sqrt(1 + 1 / B)
  
  # Tibshirani et al. (2001): smallest k with gap(k) >= gap(k + 1) - s(k + 1)
  met <- FALSE
  khat <- k.max
  if (k.max > 1L) {
    for (k in seq_len(k.max - 1L)) {
      if (gap[k] >= gap[k + 1L] - s[k + 1L]) {
        khat <- k
        met <- TRUE
        break
      }
    }
  }
  
  # Outcome, with a recommendation
  if (k.max == 1L) {
    status <- "untested"
    k_rec <- NA_integer_
    recommendation <- "Only k = 1 was tested (k.max = 1). Increase k.max to test for clusters."
    warning(recommendation, call. = FALSE)
  } else if (met && khat == 1L) {
    status <- "no_clusters"
    k_rec <- 1L
    recommendation <- paste0("k = 1 is preferred within k = 1..", k.max, ": adding clusters ",
                             "does not raise the gap beyond its standard error relative to ",
                             "this reference. Only k <= ", k.max, " was tested, so increase ",
                             "k.max before concluding there is no cluster structure.")
  } else if (met) {
    status <- "selected"
    k_rec <- khat
    recommendation <- paste0("k = ", khat, " is recommended: gap = ", round(gap[khat], 3),
                             " (s = ", round(s[khat], 3), "). Confirm the reference is realistic ",
                             "and that the clusters are stable (cluster_stability()).")
  } else if (all(gap <= 0)) {
    status <- "no_clusters"
    k_rec <- 1L
    khat <- 1L
    recommendation <- paste0("k = 1 is preferred within k = 1..", k.max, ": no tested k has a ",
                             "gap above the reference, so the paths are no more clustered than ",
                             "the null for k <= ", k.max, ". Increase k.max to check larger k ",
                             "before concluding there is no cluster structure.")
  } else {
    status <- "upper_bound"
    k_rec <- NA_integer_
    recommendation <- paste0("No k recommended: the gap is still increasing at k = ", k.max,
                             ", so the rule was not satisfied. k = ", k.max, " is only an upper ",
                             "bound. Increase k.max or use a realistic reference before ",
                             "reporting a cluster number.")
    warning(recommendation, call. = FALSE)
  }
  
  structure(
    list(
      k = khat,
      recommended_k = k_rec,
      status = status,
      recommendation = recommendation,
      gap = data.frame(k = seq_len(k.max), logW = logW_obs, logW_ref = ref_mean,
                       gap = gap, s = s),
      B = B, method = method, dist = x$dist
    ),
    class = "tTgap"
  )
}

#' @export
print.tTgap <- function(x, ...) {
  cat("Gap statistic (", x$method, ", ", x$dist, " distance, B = ", x$B, ")\n", sep = "")
  cat("Selection status: ", x$status, "\n", sep = "")
  cat("Recommendation: ", x$recommendation, "\n", sep = "")
  print(x$gap, row.names = FALSE, digits = 3)
  invisible(x)
}

#' Plot a gap statistic object
#'
#' Plots the gap curve with its standard errors (`which = "gap"`) and the
#' observed and reference within-cluster dispersion (`which = "logW"`). The
#' recommended number of clusters is marked with a dashed vertical line. For the
#' status `"upper_bound"` no line is drawn, and the status is printed under the
#' title.
#'
#' @param x object of class `"tTgap"` (output of [gap_statistic()]).
#' @param which character. Panels to draw: `"gap"`, `"logW"` or both.
#' @param ... not used.
#'
#' @returns `x`, invisibly.
#' @export
#' 
#' @seealso [gap_statistic()]
#'
#' @examples
#' \donttest{
#' data(tT_paths)
#' pd <- path_diss(tT_paths$paths, dist = "L1")
#' g <- suppressWarnings(gap_statistic(pd, k.max = 5, B = 5,
#'   constraints = tT_paths$constraints, seed = 1))
#' plot(g)
#' }
plot.tTgap <- function(x, which = c("gap", "logW"), ...) {
  which <- match.arg(which, several.ok = TRUE)
  g <- x$gap
  op <- graphics::par(mfrow = c(1, length(which)), mar = c(4.5, 4.5, 3, 1))
  on.exit(graphics::par(op))
  
  mark_k <- function() {
    if (!is.na(x$recommended_k)) {
      graphics::abline(v = x$recommended_k, lty = 2, col = "steelblue")
    }
    graphics::mtext(paste("status:", x$status), side = 3, line = 0, cex = 0.75)
  }
  
  if ("gap" %in% which) {
    ylim <- range(c(g$gap - g$s, g$gap + g$s, 0))
    graphics::plot(g$k, g$gap, type = "b", pch = 19, ylim = ylim, xaxt = "n",
                   xlab = "Number of clusters k", ylab = "Gap(k)",
                   main = "Gap statistic")
    graphics::axis(1, at = g$k)
    graphics::arrows(g$k, g$gap - g$s, g$k, g$gap + g$s,
                     angle = 90, code = 3, length = 0.05)
    graphics::abline(h = 0, lty = 3)
    mark_k()
  }
  
  if ("logW" %in% which) {
    ylim <- range(c(g$logW, g$logW_ref))
    graphics::plot(g$k, g$logW, type = "b", pch = 19, ylim = ylim, xaxt = "n",
                   xlab = "Number of clusters k", ylab = "log W(k)",
                   main = "Within-cluster dispersion")
    graphics::axis(1, at = g$k)
    graphics::lines(g$k, g$logW_ref, type = "b", pch = 1, lty = 2)
    graphics::legend("topright", legend = c("observed", "reference mean"),
                     lty = c(1, 2), pch = c(19, 1), bty = "n", cex = 0.8)
    mark_k()
  }
  
  invisible(x)
}