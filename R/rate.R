#' Cooling rates
#'
#' Computes the cooling rate for each segment of a set of time-temperature
#' paths. Each row is a vertex on a path. The segment attached to a row runs
#' from the previous (older) vertex on the same path to that row. Time is age
#' in Ma (millions of years before present), so paths run from old to young.
#'
#' @inheritParams path_diss
#'
#' @returns data.frame with the same number of rows and the same row order
#'   as `x`, containing the original `segment`, `time` and `temperature`
#'   columns plus:
#'   \describe{
#'     \item{t_old}{Age (Ma) of the previous, older vertex on the same path.
#'       `NA` for the first vertex of each path.}
#'     \item{T_old}{Temperature (&deg;C) at the previous, older vertex.
#'       `NA` for the first vertex of each path.}
#'     \item{dt_Myr}{Segment duration in Myr, `t_old - time`.}
#'     \item{dT_degC}{Temperature change across the segment in &deg;C,
#'       `T_old - temperature`. Positive when cooling.}
#'     \item{rate}{Cooling rate in &deg;C/Myr, `dT_degC / dt_Myr`. Positive values
#'       indicate cooling and negative values indicate heating. `NA` when the
#'       duration is zero (duplicate ages) or the segment is undefined.}
#'   }
#'
#' @details
#' Segments are assigned to the vertex that ends them, so the first vertex of
#' each path has no segment and returns `NA`. Duplicate ages within a path give
#' a zero duration, which returns `NA` rather than `Inf`.
#'
#' @importFrom data.table as.data.table setorder fifelse setcolorder shift .I `:=`
#'
#' @seealso [filter_cooling()]
#'
#' @export
#'
#' @examples
#' data(tT_paths)
#' res <- cooling_rates(tT_paths)
#' subset(res, segment == 1)
cooling_rates <- function(x) {
  if (inherits(x, "HeFTy")) x <- x$paths
  dt <- as.data.table(x)
  
  # Remember the original row order
  dt[, row_id := .I]
  
  # Oldest -> youngest within each path (time = Ma before present)
  setorder(dt, segment, -time)
  
  # Previous (older) vertex on the same path
  dt[, `:=`(t_old = shift(time), T_old = shift(temperature)), by = segment]
  
  dt[, dt_Myr  := t_old - time]          # > 0 for a true segment, 0 for duplicate ages
  dt[, dT_degC := T_old - temperature]   # > 0 when cooling
  dt[, rate := fifelse(dt_Myr > 0, dT_degC / dt_Myr, NA_real_)]

  # Restore input order and length
  setorder(dt, row_id)
  dt[, row_id := NULL]
  setcolorder(dt, c("segment", "time", "temperature",
                    "t_old", "T_old", "dt_Myr", "dT_degC", "rate"))
  as.data.frame(dt[])
}
#' Filter time-temperature paths based on cooling/heating rates
#' 
#' Remove implausible time-temperature paths from HeFTy output
#' 
#' @inheritParams cooling_rates
#' @param max_rate numeric. Maximum cooling rate (&deg;C/Myr) allowed. 
#' **This number depends on the tectonic setting and has to be critically assessed by the user**. 
#' `50` by default. 
#' @param min_duration numeric. Threshold for minimum duration of `max_rate` in Myr. `0.5` by default. 
#' This allows shorter segments above the threshold. Thus, a fast but brief 
#' excursions in the cooling rate is allowed as this can be due to a modelling artifact.
#' @param use_abs logical. Whether to use the absolute cooling/heating rate. `TRUE` by default
#' @param add_rates logical. Whether the rates should be appended to the output. `TRUE` by default
#' 
#' @return same object class as input containing only rate-filtered paths. If `add_rates=TRUE`, 
#' the cooling rates are appended.
#' 
#' @details 
#' The rate threshold `max_rate` depends on the tectonic setting and has to be 
#' critically assessed by the user. 
#' For example, in an exhumation setting, a rule-of-thumb cooling rate is the 
#' exhumation rate \eqn{\times} geothermal gradient:
#' Thus for 10 mm/yr (=10 km/Myr) exhumation and a geothermal gradient of 25 &deg;C/km, 
#' the cooling rate is approximately 250 &deg;C/Myr.
#' 
#' 
#' @export
#' 
#' @seealso [cooling_rates()]
#' 
#' @examples
#' data(tT_paths)
#' res <- filter_cooling(tT_paths, max_rate = 50, min_duration = 0.25)
#' head(res$paths)
#' 
#' # Fraction of 'realistic' paths:
#' length(unique(res$path$segment)) / length(unique(tT_paths$path$segment)) 
filter_cooling <- function(x, max_rate = 50, min_duration = 0.5, use_abs = TRUE, add_rates = TRUE) {
  rates <- cooling_rates(x)
  
  stopifnot(is.numeric(max_rate), length(max_rate) == 1L, max_rate > 0, min_duration >= 0)
  
  r    <- rates$rate
  dur  <- rates$dt_Myr
  test <- if (use_abs) abs(r) else r

  # A path is unrealistic if any of its segments reaches the threshold.
  # NA rates (e.g. first vertex of each path) do not count as unrealistic.
  
  unrealistic <- !is.na(test) & !is.na(dur) & test >= max_rate & dur >= min_duration
  
  bad_paths <- unique(rates$segment[unrealistic])
  keep      <- !(rates$segment %in% bad_paths)
  
  res <- rates[keep, , drop = FALSE]
  
  if(inherits(x, "HeFTy")){
    if(add_rates) {
      x$paths <- res
    } else {
      x$paths <-  x$paths[keep, , drop = FALSE]
    }
    return(x)
  } else {
    if(add_rates) res else x[, , drop = FALSE]
  }
}