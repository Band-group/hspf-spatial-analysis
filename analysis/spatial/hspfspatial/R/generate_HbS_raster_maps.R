#' Generate and (optionally) save raster maps from HbS predictions
#'
#' @description
#' Generate and (optionally) save raster maps from HbS predictions
#' This includes mean, qunatiles, sd and inter-quartile range.
#'
#' @param predictions Predictions object from HbS model fit
#' @param saveraster Should rasters be saved?
#' @param saverastername Name of raster save file
#' @param savepath Path (folder) for raster save file
#' 
#' @return A list of generated rasters
#'
#' @export
# 
generate_raster_maps <- function(predictions, saveraster = FALSE, saverastername, savepath = args$outdir) {
	coords <- st_coordinates(predictions$prediction_locations)
	myraster <- list()
	for (j in c('mean', 'q25', 'q50', 'q75', 'sd', 'iqr')) {
		values <- predictions[[j]]	# Extract prediction values
		xyz <- data.frame(coords, value = values)
		myraster[[j]] <- rast(xyz, crs = "+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0")
		if (saveraster) {
			writeRaster(myraster[[j]], paste0(savepath, "/", saverastername, "_", j, '.tif'), overwrite = TRUE)
		}
	}
	message(paste0("++ Raster maps saved as ", savepath, "/", saverastername, "..."))
	return(myraster)
}
