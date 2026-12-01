#' Substitute a set of fixed patterns with replacements in a string.
#'
#' @description
#' Substitute a set of fixed patterns with replacements in a string.
#' Patterns must be included as {pattern} in the string.
#'
#' @param string The string in which to look for patterns
#' @param replacements A named list, names will be replaced with values
#'
#' @return The substituted string
#'
#' @export
# 
substitute_strings <- function( string, replacements ) {
	result = string
	for( thing in names( replacements )) {
		result = stringr::str_replace_all(
			result[],
			stringr::fixed(sprintf( '{%s}', thing )),
			replacements[[thing]]
		)
	}
	return( result )
}
