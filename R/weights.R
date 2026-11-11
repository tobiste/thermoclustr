#' Resolve per-path weights
#'
#' @param x data.frame of path vertices (columns `segment`, and `Comp_GOF` if the
#' goodness-of-fit is needed).
#' @param weights `"none"`, `"GOF"`, a function applied to the goodness-of-fit
#' of each path (e.g. [gof_weighting()]), or a numeric vector with one weight per
#' path (named by segment, or in order of first appearance of the segments).
#' @param ids character. Segment ids (order of the result).
#' @returns numeric vector, named by `ids`.
#' @noRd
resolve_path_weights <- function(x, weights, ids = unique(as.character(x$segment))) {
  seg <- as.character(x$segment)
  gof <- function() {
    if (!"Comp_GOF" %in% names(x)) stop("Column `Comp_GOF` is required to weight paths by goodness-of-fit.", call. = FALSE)
    as.numeric(tapply(x$Comp_GOF, factor(seg, levels = ids), function(v) v[1]))
  }
  if (is.function(weights)) {
    w <- weights(gof())
  } else if (is.character(weights)) {
    weights <- match.arg(weights, c("none", "GOF"))
    w <- if (weights == "none") rep(1, length(ids)) else gof()
  } else if (is.numeric(weights)) {
    if (!is.null(names(weights))) {
      if (!all(ids %in% names(weights))) stop("`weights` has no value for some paths.", call. = FALSE)
      w <- as.numeric(weights[ids])
    } else {
      if (length(weights) != length(ids)) {
        stop("`weights` must have one value per path (", length(ids), "), not ", length(weights), ".", call. = FALSE)
      }
      w <- as.numeric(weights)
    }
  } else {
    stop("`weights` must be \"none\", \"GOF\", a function, or a numeric vector.", call. = FALSE)
  }
  if (length(w) != length(ids) || anyNA(w) || any(!is.finite(w)) || any(w < 0)) {
    stop("Path weights must be finite, non-negative numbers (one per path).", call. = FALSE)
  }
  stats::setNames(w, ids)
}
