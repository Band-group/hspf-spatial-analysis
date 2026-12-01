#' Load data for a forest plot
#'
#' @description
#' Load model fit forest plot data from different areas and loci
#'
#' @param areas A vector of geographical area names
#' @param loci a vector of loci names
#' @param template The filename template with '{locus}' and '{area}' included.
#'
#' @return A data frame with the results
#'
#' @export
# 
load.forestplot.data <- function(
	areas,
	loci = sprintf( "Pfsa%d", 1:4 ),
	template
) {
	result = tibble::tibble()
	for( area in areas ) {
		for( locus in loci ) {
			filename = substitute_strings( template, list(
				locus = locus,
				area = area
			))
			print( filename )
			if( file.exists( filename )) {
				X = readRDS( filename )
				sampled.parameters = (
					X$sampled.parameters
					%>% mutate(
						N = sum( X$data$N ),
						`Pfsa+` = sum( X$data$`Pfsa+` ),
						number_of_hexagons = nrow(X$data)
					)
				)
				X$area = factor( X$area, levels = rev(areas))
				result = bind_rows(
					result,
					bind_cols(
						locus = locus,
						area = area,
						sampled.parameters
					)
				)
			}
		}
	}
	return( result )
}