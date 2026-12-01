#' Calculate regression slope
#'
#' @description
#' Calculate regression slope, defined as difference betwen f_HbAS/SS=20% and 10%.
#'
#' @return The calculated slope.
#'
#' @export
# 
calc_hspf_slope <- function(intercept, beta, log_nu) {
  hspfspatial::gl(0.2, list(intercept = intercept, beta = beta, log_nu = log_nu)) -
  hspfspatial::gl(0.1, list(intercept = intercept, beta = beta, log_nu = log_nu))
}
