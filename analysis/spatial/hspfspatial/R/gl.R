#' Generalised logistic (inverse) link function used in the analysis
#'
#' @description
#' Generalised logistic (inverse) link function used in the analysis
#'
#' @param v The value or vector of values at which to evaluate the link
#' 
#' @param parameters A list of parameters.  Must have 'intercept', 'beta', and 'log_nu' values.
#' 
#' @return The values transformed by the link function.
#'
#' @export
# 
gl = function( v, parameters ) {
	x = parameters[['intercept']] + parameters[['beta']]*v
	nu = exp( parameters[['log_nu']] )
	return( 1/(1 + exp(-x))^(1/nu))
}
