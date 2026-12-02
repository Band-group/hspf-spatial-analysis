#' Load Pf data points and return as a spatial data frame
#'
#' @description
#' Load Pf data points and return as a wide format spatial data frame
#' This has different columns for the Pfsa1-4 variants.
#'
#' @param filename Filename of the Pf genotype database
#'
#' @return A spatial data frame
#'
#' @export
load_pfsf_wide = function( filename ) {
	library( RSQLite )
	library( dplyr )
	################################################################################
	# Load Pf data and create spatial points
	db <- dbConnect( dbDriver("SQLite"), filename )
	pfsource <- (
		dbGetQuery(db, "SELECT * FROM by_sample WHERE exclude == 'no'")
		%>% mutate( N = `ref` + `nonref` )
	)
	dbDisconnect(db)#end connnection when finished the work

	# FIXME: the data is now long form, i.e. each variant is in a different row.
	# For now, I will fix this function to return what it always used to, i.e. wide form data,
	# but in future we may want to update downstream code to work with long form data instead.
	pfsa1 = (
		pfsource
		%>% dplyr::filter( locus == 'Pfsa1' )
		%>% dplyr::select(
			ID, source, datatype, latitude, longitude, country,
			`Pfsa1_+` = `nonref`, `Pfsa1_N` = `N`
		)
	)

	pfsa2 = (
		pfsource
		%>% dplyr::filter( locus == 'Pfsa2' )
		%>% dplyr::select(
			ID,
			`Pfsa2_+` = `nonref`, `Pfsa2_N` = `N`
		)
	)

	pfsa3 = (
		pfsource
		%>% dplyr::filter( locus == 'Pfsa3' )
		%>% dplyr::select(
			ID,
			`Pfsa3_+` = `nonref`, `Pfsa3_N` = `N`
		)
	)

	pfsa4 = (
		pfsource
		%>% dplyr::filter( locus == 'Pfsa4' )
		%>% dplyr::select(
			ID,
			`Pfsa4_+` = `ref`, `Pfsa4_N` = `N`
		)
	)

	pf = (
		pfsa1
		%>% left_join( pfsa2, by = "ID" )
		%>% left_join( pfsa3, by = "ID" )
		%>% left_join( pfsa4, by = "ID" )
	)

	return( pf )
}
