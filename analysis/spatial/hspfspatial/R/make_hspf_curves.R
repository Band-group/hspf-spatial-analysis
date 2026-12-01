#' Make hspf model fit curves for each of a set of posterior sampled parameter values
#'
#' @description
#' Make hspf model fit curves for each of a set of posterior sampled parameter values
#'
#' @return A data frame with x values and y values, for each posterior sample
#'
#' @export
# 
make_hspf_curves = function(
	sampled.parameters,
	at = seq( from = 0.05, to = 0.3, by = 0.05 ),
	link_fn = function( v, parameters ) {
		x = parameters[['intercept']] + parameters[['beta']]*v
		nu = exp( parameters[['log_nu']] )
		return( 1/(1 + exp(-x))^(1/nu))
	}
 ) {
	make_hspf_curve = function( parameters ) {
		return(
			tibble(
				x = at,
				y = link_fn( at, parameters )
			)
		)
	}
	sampled.parameters$posterior.sample = 1:nrow( sampled.parameters )
	curves = (
		sampled.parameters
		%>% group_by( posterior.sample )
		%>% reframe( make_hspf_curve( pick( intercept, beta, log_nu )) )
	)
	return( curves )	
}