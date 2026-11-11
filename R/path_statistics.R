#' Path statistics
#'
#' Provides binned statistics (mean, median, IQR, quantiles, etc.) of modeled t-T paths.
#'
#' @param x either an object of class `"HeFTy"` (output of [read_hefty()]) or
#' a `data.frame` containing the `time` and `temperature` columns of the modeled
#' paths.
#' @param w numeric vector. Weights for each path segment. 
#' @param breaks either a numeric vector of two or more unique cut points or a
#' single number (greater than or equal to 2) giving the number of intervals
#' into which `x` is to be cut.
#' 
#' @seealso [gof_weighting()] for rescaling goodness-of-fit values to weights.
#'
#' @importFrom dplyr group_by summarise select filter
#' @importFrom purrr map_dbl
#' @importFrom Hmisc wtd.quantile wtd.var
#'
#' @return tibble.
#' @export
#'
#' @examples
#' data(tT_paths)
#' path_statistics(tT_paths, w = gof_weighting(tT_paths$paths$Comp_GOF))
path_statistics <- function(x, w = NULL, breaks = 50) {
  if (inherits(x, "HeFTy")) x <- x$paths

  x$bins <- cut(x$time, breaks = breaks)
  if (is.null(w)) w <- rep(1, nrow(x))
  x$w <- w

  dplyr::group_by(x, dplyr::across(dplyr::all_of("bins")), .add = TRUE) |>
    dplyr::filter(!is.na(.data$time), !is.na(.data$temperature)) |>
    dplyr::summarise(
      time_min = min(.data$time, na.rm = TRUE),
      time_median = Hmisc::wtd.quantile(.data$time, .data$w, probs = 0.5, na.rm = TRUE),
      time_max = max(.data$time, na.rm = TRUE),
      temp_mean = Hmisc::wtd.mean(.data$temperature, .data$w, na.rm = TRUE),
      temp_sd = weighted_sd(.data$temperature, .data$w, na.rm = TRUE),
      temp_IQR = diff(Hmisc::wtd.quantile(.data$temperature, .data$w, probs = c(0.25, 0.75), na.rm = TRUE)),
      temp_median = Hmisc::wtd.quantile(.data$temperature, .data$w, probs = 0.5, na.rm = TRUE),
      temp_q = list(Hmisc::wtd.quantile(.data$temperature, .data$w, probs = c(0.05, 0.95), na.rm = TRUE)),
      temp_max = max(.data$temperature, na.rm = TRUE),
      temp_min = min(.data$temperature, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      temp_5 = purrr::map_dbl(.data$temp_q, 1),
      temp_95 = purrr::map_dbl(.data$temp_q, 2)
    ) |>
    dplyr::select(-dplyr::all_of("temp_q"))
}




weighted_sd <- function(x, w, ...){
  sqrt(Hmisc::wtd.var(x, w, ...))
}

