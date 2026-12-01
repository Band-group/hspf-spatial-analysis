#' Make a plot of HbS map with Pf points optionally overlayed, as in Fig 1b
#'
#' @description
#' Make a plot of HbS map with Pf points optionally overlayed, as in Fig 1b
#'
#' @return A list containing the plot and the legend
#'
#' @export
# 
hspf_map_plot <- function(
	sp.domain,
	discrete.grid,
	inset,
	hbssf,
	pfsf = NULL,
	flatcrs,
	sizept,
	maphbs = TRUE,
	mappf = TRUE,
	pfvarsize = FALSE,
	pt.thick = 1,
	pfcoltype = 'country',
	viridisoption = viridisoption,
	countrybordercol = 'gray97',
	countrybuffer = FALSE,
	HbSbreaks = HbSbreaks,
	HbSlabels = HbSlabels,
	aesthetic = list(
		oceancolor		= "transparent",	 # Ocean fill color
		landcolor		= "#bdbdbd",				 # Land color (medium grey)
		lakecolor		= "#2d56af"
	)	
) {
	boundarywidth <- 0.5 * pt.thick
	
	# If sp.domain is provided as a list, extract boundaries accordingly
	if (class(sp.domain)[1] == "list") {
		myboundary	<- suppressMessages(world_sf[world_sf$sovereignt %in% sp.domain[[1]], ])
		allboundary <- suppressMessages(world_sf[world_sf$sovereignt %in% unlist(sp.domain), ])
	} else {
		myboundary	<- sp.domain
		allboundary <- myboundary
	}
	# Define ocean surrounding the boundary
	oceanaround <- sf::st_make_valid(suppressWarnings(suppressMessages(sf::st_difference(myboundary, world_sf,show_col_types = FALSE))))
	# if ((nrow(myboundary)  < 130 )) {
	# 	allland <- st_intersection(world_sf, myboundary)
	# 	
	# } else {
	#myboundary <- world_sf[!(world_sf$continent %in% c("Antarctica")), ]
	allland	 <- myboundary
		
	discrete.grid <- sf::st_make_valid(discrete.grid)

	if(inset == TRUE) {
		bufvalue <- 2.5
		box.around.country <- sf::st_bbox(suppressWarnings(suppressMessages(sf::st_buffer(myboundary,bufvalue))))
		box.around.country <- sf::st_as_sfc(box.around.country)
		box.around.country <- sf::st_set_crs(box.around.country, 4326) 
		hexas <- sf::st_crop(discrete.grid,box.around.country)
		myboundary <- sf::st_crop(world_sf,box.around.country)
	} else {
		box.around.country <- myboundary
		#hexas <- sf::st_crop(discrete.grid,box.around.country)
		#hexas <- st_intersects(discrete.grid,sf::st_boundary(box.around.country),sparse = FALSE)[, 1]
		# hexas <- discrete.grid[ which( st_intersects(discrete.grid, sf::st_union(box.around.country) , 
		# sparse = FALSE )[,1] == 1 ), ]
	}	
	hexas <- suppressWarnings(suppressMessages(sf::st_intersection(discrete.grid,box.around.country,show_col_types = FALSE)))
	lakes.around.country <- suppressWarnings(suppressMessages(sf::st_crop(lakaf_sf,box.around.country)))
	boundaries.around.country <- suppressMessages(sf::st_union(box.around.country,show_col_types = FALSE))
	
	hbsp <- (
		ggplot()
		+ geom_sf( data = oceanaround, fill = aesthetic$oceancolor, col = NA )	 # Ocean background
		+ geom_sf( data = allland, fill = aesthetic$landcolor, col = NA )
		+ geom_sf( data = hexas, aes(fill = HbS), col = 'gray45', linewidth = pt.thick/3, key_glyph = draw_key_hex_custom)
		+ geom_sf( data = lakes.around.country,fill = aesthetic$lakecolor, col = 'transparent')
		+ geom_sf( data = box.around.country, fill = 'transparent', col = countrybordercol, linewidth = boundarywidth)
		+ geom_sf( data = myboundary, fill = 'transparent', col = countrybordercol, linewidth = boundarywidth )
		+ scale_fill_viridis_c(
			alpha = 0.5,
			option = viridisoption$scale,
			name = "HbS frequency\nmean estimate",
			direction = viridisoption$direction,
			na.value = "transparent",
			breaks = HbSbreaks,
			labels = HbSlabels,
			guide = guide_legend(override.aes = list(alpha = 0.5), order = 2, ncol = 1)
		)
	)
	# Optionally overlay raw HbS data points
	if (maphbs) {
		if (countrybuffer) {
			boundaries.around.country <- suppressWarnings(suppressMessages(st_buffer(boundaries.around.country, 1)))
		}
		hbssfdf <- suppressMessages(hbssf[boundaries.around.country, ])
		hbsp <- hbsp +
			geom_sf(data = hbssfdf, aes(color = Dataset), shape = 22, fill = "#EFAC00",
							size = sizept, linewidth = boundarywidth,alpha=0.8) +
			scale_color_manual(values = c("black", "white"), name = "HbS dataset",
												 guide = guide_legend(override.aes = list(alpha = 1), order = 1))
	}
	
	# Optionally overlay Pf data points (with variable point size if desired)
	if (mappf) {
		if (!pfvarsize) {
			pfsfdf <- suppressMessages(pfsf[boundaries.around.country, ])
			if(pfcoltype == 'country') {			
		  		hbsp <- (
				hbsp
				+ ggnewscale::new_scale_colour()
				+ ggnewscale::new_scale_fill()
				+ geom_sf(
					data = pfsfdf,
					aes(shape = datatype,fill=as.factor(country)),
					color = 'gray35',
					alpha = 0.95,
					size = sizept,
					linewidth = 0.01
				  )
				+ scale_fill_manual( values = country.colours() 
				  )
		  )
			} else {
			  hbsp <- (
			    hbsp
			    + ggnewscale::new_scale_colour()
			    + geom_sf(
			      data = pfsfdf,
			      aes(shape = datatype),
			      color = 'gray35',
			      fill = "#28A87D",
			      alpha = 0.95,
			      size = sizept,
			      linewidth = 0.01
			    )
			  )
			  
			}
		  hbsp <- (
		    hbsp
				+ scale_shape_manual(
					values = c(21, 24),
					name = "Pfsa type",
					guide = guide_legend(override.aes = list(alpha = 1), order = 4)
				)
			)
		} else {
			pfsizebreaks <- unique(sapply(exp(seq(0, log(max(pfsf$N, na.rm = TRUE)), length.out = 6)), custom_round))
			hbsp <- (
				hbsp
				+ ggnewscale::new_scale_colour()
				+ geom_sf(
					aes(size = N, shape = datatype),
					fill = 'chartreuse',
					alpha = 0.9,
					linewidth = 0.3
				)
				+ scale_shape_manual(
					values = c(21, 22),
					name = "Pfsa type",
					guide = guide_legend(override.aes = list(alpha = 1), order = 4)
				)
				+ scale_size_continuous(
					range = c(1, 10),
					limits = c(0, max(pfsizebreaks) + 1),
					breaks = pfsizebreaks, name = "Pf+\nsample size",
					guide = guide_legend(override.aes = list(alpha = 1), order = 5)
				)
			)
		}
	}
	
	hbsplegend <- hbsp + guides (fill="none") + theme(legend.position = 'bottom', legend.direction = "vertical", text = element_text(family = "sans"))
	legendfig <- ggpubr::as_ggplot(ggpubr::get_legend(hbsplegend))
	
	hbsp <- hbsp +
		coord_sf(crs = flatcrs, expand = TRUE) +
		theme_void(base_family = "sans") + theme(legend.position = "none")
	
	return(list(hbsp, legendfig))
}
