library( dplyr )
functions <- c(
  "echo",
  "install.prerequisites",
  "load.entry.from.Rdata",
  "mkdir_recursive",
  "check.excluded",
  "get_prediction_locations",
  "diagnose.plot",
  "generate_raster_maps",
  "generate_diagnostic_plot",
  "stackplots",
  "greyredyellowpal",
  "dfToSpatialPts",
  "makemesh",
  "makespde",
  "makeinlastack.binomial",
  "makeinlaformula",
  "runinla.binomial",
  "fit_inla_binomial_model",
  "load.continent.shapes",
  "load.continent.shapes.terra",
  "load.and.crop.map",
  "inverse.logit",
  "load.piel_et_al_data",
  "load.extended_data",
  "compute.as.counts",
  "local.find.correlation",
  "local.plot.field",
  "process_bio",
  "process_rh",
  "process_pf",
  "process_ahf",
  "process_popden",
  "inla_exec",
  "inlahyperuser",
  "predict_inla_binomial_model",
  "predict_values",
  "fig1b.plot",
  "fig1.plot",
  "fast_mask",
  "process_model",
  "compute.S.frequency",
  "convert_scientific_to_numeric",
  "plot.hbs",
  "spatial_model",
  "process_country",
  "diagnostic_plot_priors",
  "compute.HbS.prediction.extent",
  "build.continent.covariates",
  "pf_adm2_agg",
  "aggregate_to_polygons",
  "aggregate_pf_data_in_polygons",
  "country.colours",
  "aggregate_pf_across_polygons",
  "load_HbS_mean",
  "logistic",
  "draw_key_hex_custom"
)
result = tibble::tibble()
for( name in functions ) {
	matches = system(
		sprintf( 'grep --no-messages -w -O %s * code/* code/*/* rules/* rules/*/* | grep -v "Is a directory"', name ),
		intern = TRUE
	)
	result = dplyr::bind_rows(
		result,
		tibble::tibble(
			name = name,
			file = stringr::str_extract( matches, "^[^:]*"),
			detail = stringr::str_replace( stringr::str_extract( matches, ":.*$"), "^:", "" ),
		)
	)
}

# Remove unwanted things
result = result %>% filter( !file %in% c( "rules/scripts/locate_function_usage.R", "all_functions.txt" ) )

# Remove lines in functions.R that are '<- function()' or '= function()'
w = intersect(
	grep( "code/functions.R", result$file ),
	union(
		grep( "<- *function[(]", result$detail ),
		grep( "= *function[(]", result$detail )
	)
)
if( length(w) > 0 ) {
	result = result[-w,]
}

write( functions[ !functions %in% result$name ], file = "unused_functions.txt", ncol = 1 )

