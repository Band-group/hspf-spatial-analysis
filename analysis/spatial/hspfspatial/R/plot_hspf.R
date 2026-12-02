#' Make plot of hspf model fit, including points and curves
#'
#' @description
#' Make plot of hspf model fit with points and curves
#'
#' @return A ggplot2 plot.
#'
#' @export
# 

plot_hspf = function(
	hspfrdspath,
	uncertainty = "lines", # or "areas" or "simple"
	max_size    = 9,       # default of max circle size for plot
	show_fit_line    = TRUE,
	show_size_legend = TRUE,
	show_tzadf       = TRUE,
	show_intervals   = FALSE,
	xlim = c( 0, 0.3 ),
	ylim = c( 0, 1 ),
	at = list(
		x = c(0.05,0.15,0.25 ),
		y = seq(0,1,0.25)
	),
	panel_title  = NULL,                     # NEW: e.g. "Pfsa1+", shown as an italic strip title
	show_y_title = TRUE ,                    # NEW: FALSE hides the y-axis title on interior columns
	show_x_title = FALSE,
	show_x_axis  = FALSE
) {
	hspf <- readRDS( hspfrdspath )
	hspf$data$grid = hspf$data$centroid = NULL
	# Detect which Pfsa variant (Pfsa1, Pfsa2, Pfsa3, Pfsa4...) this fit corresponds
	# to from the input file path, for labeling purposes only.
	pfsa_label <- regmatches( hspfrdspath, regexpr( "Pfsa[0-9]+", hspfrdspath ) )
	if( length( pfsa_label ) == 0 ) pfsa_label <- "Pfsa"

	link_fn = list(
		logit = function( v, parameters ) {
			x = parameters[['intercept']] + parameters[['beta']]*v
			return( exp(x)/(1+exp(x)) )
		},
		`generalised-logit` = function( v, parameters ) {
			x = parameters[['intercept']] + parameters[['beta']]*v
			nu = exp( parameters[['log_nu']] )
			return( 1/(1 + exp(-x))^(1/nu))
		},
		linear = function( v, parameters ) {
			x = parameters[['intercept']] + parameters[['beta']]*v
			return( pmax( pmin( x, 0.999 ), 0.001 ))
		}
	)[[hspf$link]]

	hbsmatrix = as.matrix( hspf$data[, grep( "posterior_sample", colnames( hspf$data ))] )
	hspf$data$hbsm = rowMeans( hbsmatrix )
	hspf$data = hspf$data %>% mutate(
		HbAS_or_SS = hbsm^2 + 2 * hbsm*(1-hbsm),
		HbAS_or_SS_lower = sapply( 1:nrow( hbsmatrix ), function(i) {
			quantile( hbsmatrix[i,]^2 + 2*hbsmatrix[i,]*(1-hbsmatrix[i,]), 0.025 )
		}),
		HbAS_or_SS_upper = sapply( 1:nrow( hbsmatrix ), function(i) {
			quantile( hbsmatrix[i,]^2 + 2*hbsmatrix[i,]*(1-hbsmatrix[i,]), 0.975 )
		})
	)
	hspf$data$country = factor( hspf$data$majority_country, levels = unique(hspf$data$majority_country))
	
	# Replace long country names with shorter versions
	replacements <- c(
		"Burkina_Faso" = "Burkina Faso",
		"Democratic_Republic_of_the_Congo" = "DRC",
		"Cote_dIvoire" = "Cote d'Ivoire",
		"Papua_New_Guinea" = "Papua New Guinea"
	)
	hspf$data = hspf$data %>% mutate(
		country = if_else(as.character(country) %in% names(replacements),
						replacements[as.character(country)],
						as.character(country))
	)
	hspf$data$country = factor( hspf$data$country, levels = unique(hspf$data$country) )

	curves = make_hspf_curves(
		hspf$sampled.parameters %>% slice_sample( n = 1000 ),
		at = seq( from = 0, to = 0.3, by = 0.01 ),
		link_fn
	)
	
	curves.mean <- (
		curves
		%>% group_by(x)
		%>% summarise( y = mean(y) )
	)
	# Compute summary statistics for each x
	curves_summary <- (
		curves
		%>% group_by(x)
		%>% summarise(
			y_median = median(y),
			y_Q25 = quantile(y, 0.25),
			y_Q75 = quantile(y, 0.75),
			y_Q10 = quantile(y, 0.10),
			y_Q90 = quantile(y, 0.90),
			y_Q05 = quantile(y, 0.05),
			y_Q95 = quantile(y, 0.95)
		)
	)

	{
		country.palette = country.colours()
		if( is.null( at )) {
			at = list(
				x = seq( from = xlim[1], to = xlim[2], by = 0.05 ),
				y = seq( from = ylim[1], to = ylim[2], by = 0.2 )
			)
		}
		ycol = "Pfsa+"
		ncol = "N"

		hspf$data$type = factor( "WGS", levels = c( "WGS", "MIP" ))
		hspf$data$type[ hspf$data$sources %in% c( 'Verity et al 2021', 'Moser et al 2021' )] = "MIP"
		# Plot WGS on top, if you need to
		hspf$data = hspf$data %>% arrange( desc( type ))
		
		#illustrate 95CI for a location in Tanzania########################
		tzadf <- hspf$data[hspf$data$country=='United Republic of Tanzania',]
		#take 17th row, with HbAS_or_SS of 0.11695021
		tzadf <- tzadf[tzadf$HbAS_or_SS>0.115 & tzadf$HbAS_or_SS<0.118,] 
		if(nrow(tzadf)>0) {
		#print
		echo(paste0('\nSingle point illustrated in fig1, Tanzania is lon/lat:(',tzadf$longitude,
		'/',tzadf$latitude,")\n"))

		tzasamples = as.matrix(tzadf[, grep("posterior_sample", colnames(tzadf))])
		tzaCIs = apply(tzasamples, 1, function(x) quantile(x, probs = c(0.025, 0.975)))
		# Add lower and upper bounds of HbS 95CIs
		tzadf = tzadf %>% mutate( 
			HbAS_or_SS_low = tzaCIs[1, ]^2 + 2 * tzaCIs[1, ]*(1-tzaCIs[1, ]),
			HbAS_or_SS_upp = tzaCIs[2, ]^2 + 2 * tzaCIs[2, ]*(1-tzaCIs[2, ])
		)
		# Add lower and upper bounds of Pf 95CIs
		alpha <- 1  # Prior parameter (default for uniform prior)
		beta <- 1   # Prior parameter (default for uniform prior)
		# Compute 95% Credible Interval
		Pf_CI <- qbeta(c(0.025, 0.975), tzadf[[ycol]] + alpha, tzadf[[ncol]] -tzadf[[ycol]] + beta)
	    tzadf = tzadf %>% mutate( 
			Pf_low = Pf_CI[1],
			Pf_upp = Pf_CI[2]
		)
		}
		##################################################################
		hspf_plot = (
			ggplot(
				data = hspf$data,
				aes(
					x = HbAS_or_SS,
					y = !!sym(ycol)/!!sym(ncol)
				)
			)
			+ coord_cartesian( clip = "off" )
			+ geom_segment(
				data = tibble( x = at$x ),
				aes(
					x = x, xend = x,
					y = -0.01, yend = 0.81
				),
				linetype = 1,
				linewidth = 0.25,
				col = rgb(0,0,0,0.05)
			)
			+ geom_segment(
				data = tibble( y = at$y ),
				aes(
					x = -0.005, xend = 0.305,
					y = at$y, yend = at$y
				),
				linetype = 1,
				linewidth = 0.25,
				col = rgb(0,0,0,0.05)
			)
			+ geom_point(
				aes(
#					size = `Pfsa1_N`,
					size = `N`,
					colour = type,
					fill = country
				),
				shape = 21
			) 
		)
		if( show_intervals ) {
			hspf_plot = (
				hspf_plot
				+ geom_segment(
					aes( x = HbAS_or_SS_lower, xend = HbAS_or_SS_upper ),
					colour = rgb( 0, 0, 0, 0.2 ),
					linewidth = 0.25
				)
			)
		}
		if( uncertainty == "lines" ) {
			hspf_plot = (
				hspf_plot
				+ geom_path(
					data = curves,
					aes( x = x, y = y, group = posterior.sample ),
					linetype = 1,
					col = rgb( 0, 0, 0, 0.005 )#red green blue alpha
				)
			)
		} else if( uncertainty == "areas" ) {
			hspf_plot = (
				hspf_plot
#   			# Q05-Q95 shaded region (light gray)
 				+ geom_ribbon(data=curves_summary,
					aes(x=x,y=y_median,ymin = y_Q05, ymax = y_Q95
					), fill = "black", alpha = 0.1
				) 
 			# Q10-Q90 shaded region (gray)
				+ geom_ribbon(data=curves_summary,
					aes(x=x,y=y_median,ymin = y_Q10, ymax = y_Q90
						), fill = "black", alpha = 0.15
				) 
 			# Q25-Q75 shaded region (dark gray)
				+ geom_ribbon(data=curves_summary,
					aes(x=x,y=y_median,ymin = y_Q25, ymax = y_Q75
 					), fill = "black", alpha = 0.3
				) 
 			# Median line
				+ geom_line(data=curves_summary,
					aes(x=x,y=y_median
						), color = "black", linewidth = 0.3
				) 
			)
		} else if( uncertainty == "simple" ) {
			hspf_plot = (
				hspf_plot
 				+ geom_ribbon(
					data = curves_summary,
					aes( x=x, y = y_median, ymin = y_Q05, ymax = y_Q95 ),
					fill = rgb( 0, 0, 0, 0.1 )
				)
			)
		}

		if( show_fit_line ) {
			hspf_plot = (
				hspf_plot
				+ geom_path(
					data = curves.mean,
					aes( x = x, y = y, ),
					linetype = 1,
					linewidth = 0.5,
					col = rgb( 0, 0, 0, 0.55 )
				)
				# + geom_path(
				# 	data = curves.mean,
				# 	aes( x = x, y = y, ),
				# 	linetype = 1,
				# 	linewidth = 0.05,
				# 	col = rgb( 1, 1, 1, 0.97)
				# )
			)
		}
		if( show_tzadf && nrow(tzadf) > 0 ) {	
			hspf_plot = (
			hspf_plot
			+ geom_errorbarh(
				data = tzadf, 
				aes(xmin = HbAS_or_SS_low, xmax = HbAS_or_SS_upp, y = !!sym(ycol) / !!sym(ncol)), 
				height = 0.01,  # Small vertical bars at the ends
				color = "black",
				linewidth = 0.25
				)
			+ geom_errorbar(
				data = tzadf, 
				aes(ymin = Pf_low, ymax = Pf_upp), 
				width = 0.003,  # Small vertical bars at the ends
				color = "black",
				linewidth = 0.25
				)
			)
		}
		if (show_size_legend) {

	## ----- choose automatic legend values ------------------------

			Nmax <- 3500 #we keep this fixed to have comparison betweeen plots with various allels (SI)
			#max(hspf$data$N, na.rm = TRUE)

			exp_max <- floor(log10(Nmax))

			legend_breaks <- c(1, 10, 30) * 10^(exp_max - 1)
			legend_breaks <- legend_breaks[legend_breaks <= Nmax]

			## if there are only two breaks, prepend another one
			if(length(legend_breaks) < 3){
				legend_breaks <- c(legend_breaks[1]/3, legend_breaks)
			}

			legend_breaks <- unique(round(legend_breaks))

			## ----- convert N into plotted radius -------------------------
			
			if( is.null(max_size) ) { 
				max_size <- 9        # same as scale_size_area()
			}
			radii <- sqrt(legend_breaks / Nmax) * max_size

			## ----- legend position --------------------------------------

			legend_x <- 0.2875
			legend_y <- 0.15

			legend_data <- tibble(
				x = legend_x,
				y = legend_y,
				N = rev(legend_breaks),
				radius = rev(radii),
				display = scales::comma(rev(legend_breaks))
			)

			## text positions (just beneath each circle)
			legend_data$rel_radius <- sqrt(legend_data$N / max(legend_data$N))

			legend_data$text_y <- (
				legend_y -
				0.005 -
				0.05 * legend_data$rel_radius
			)
			hspf_plot <- (
				hspf_plot +
				geom_point(
					data = legend_data,
					aes(x = x, y = y, size = N),
					shape = 21,
					colour = "black",
					fill = NA
				)
				+ ggtext::geom_richtext(
					data = legend_data,
					aes(x = x, y = text_y, label = display),
					size = 0.65,
					vjust = 1,
					fill = "white",
					label.color = NA,      # removes border
					label.padding = grid::unit(c(0.05, 0.05, 0.05, 0.05), "pt")
				)
				+ ggtext::geom_richtext(
					data = tibble(
						x = tail(legend_data$x, 1),
						y = min(legend_data$text_y) - 0.0075,
						label = "Pfsa<br>sample size"
					),
					aes(x = x, y = y, label = label),
					size = 0.7 + 2/.pt,   # +2pt relative to the legend number labels
					hjust = 0.5,
					vjust = 1,
					lineheight = 1,
					fill = NA,
					label.color = NA
				)
			)
		}

		hspf_plot = (
			hspf_plot
			+ coord_cartesian( clip = "off" )
			+ scale_x_continuous(
				breaks = at$x,
				limits = xlim + c( -0.01, 0.01 ),
				labels = sprintf( "%.0f%%", at$x * 100 ),
				expand = c( 0, 0 )
			)
			+ scale_y_continuous(
				breaks = at$y,
				limits = ylim + c( -0.01, 0.01 ),
				labels = sprintf( "%.0f%%", at$y * 100 ),
				expand = c( 0, 0 )#,
				# sec.axis = dup_axis( name = NULL )   # mirrored right-hand axis, as in target
			)
			+ ylab( if( show_y_title ) "*Pfsa*+ frequency" else NULL )
			+ xlab( if( show_x_title ) "Combined freq. of HbAS and HbSS genotypes" else NULL )
			+ scale_fill_manual(
				values = country.palette[ levels( hspf$data$country )],
				guide = "none"
			)
			+ scale_colour_manual(
				values = c( rgb( 0, 0, 0, 0.9 ), rgb( 0, 0, 0, 0.1 ) ),
				guide = "none"
			)
			+ scale_size_area(
				max_size = max_size,
				guide = "none"
			)
			+  theme(
				axis.title.x  = ggtext::element_markdown(),
				axis.title.y  = ggtext::element_markdown()
			)
		)
	}
	if( !is.null( panel_title )) {
		hspf_plot <- hspf_plot + ggtitle( panel_title ) 
	}
	return( hspf_plot )
}
