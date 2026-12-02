#' Make a multi-locus, multi-area forest plot
#'
#' @description
#' Make a multi-locus, multi-area forest plot
#'
#' @return A ggplot2 plot.
#'
#' @export
# 
make.forestplot <- function(
	tibble,
	xname,
	yname,
	brewerstyle = "VanGogh3",
	xlim = c( -0.25, 0.50 ),
	aesthetic = list(
		bg_color = "white",
		font_family = "sans",
		labels = c(
			"Pfsa1" = "Pfsa1+",	
			"Pfsa2" = "Pfsa2+",
			"Pfsa3" = "Pfsa3+",
			"Pfsa4" = "Pfsa4+"
		)
	)
) {
	library( ggdist )
	library( ggtext )
	p <- (
		ggplot( data = tibble, aes(x = (!!sym(xname)), y = (!!sym(yname))) )
		+ geom_hline(yintercept = 0, col = "grey30", lwd=0.4, linetype='dashed' )
	#	stat_halfeye() + # to add density as shadow behind the CIs
		+ stat_interval( linewidth = 2 )
		+ stat_summary( geom = "point", fun = median, size = 1 )
		+ scale_color_manual(values = MetBrewer::met.brewer(brewerstyle)[c(1,3,4)])
		+ coord_flip( ylim = xlim, clip = "off" )
		+ guides( col = "none" )
		+ labs(
			title = "",
			x = NULL,
			y = "Difference in predicted Pfsa+ freq. at HbS freq. 20% and 10%"
		)
		+ scale_y_continuous(
			labels = scales::label_percent(scale = 100),	# Format y-axis as percentages, multiply by 100
			limits = round( xlim * 100 ),	# Make sure the limits are correct based on your data
			expand = c(0, 0)
		)	# Prevent extra space beyond the limits) +
		#add sample size on top of median values
		+ stat_summary(
			geom = "richtext",	# Allows background
			fun = median,
			aes( label = paste0("N = ", scales::comma(N)) ),
			hjust = 0.5, vjust = 0.001,
			size = 2,
		# alpha = 1,#transparency optional
			family = aesthetic$font_family,
			fill = 'NA',
			label.size = NA	# label.size = NA for no border
		#Note that for png image label.size = 0 works too but not for pdf output
		)
		+ facet_grid( ~locus, labeller = labeller( locus = aesthetic$labels ))
		+ theme_minimal( base_family = aesthetic$font_family )
		+ theme(
			axis.title.x = element_text(margin = margin(t=10)),
			axis.line.y = element_blank(),
			axis.ticks.y = element_blank(),
			axis.line.x = element_line(color = "black", linewidth =	0.5),
			axis.ticks.x = element_line(linewidth = 0.5),
			panel.spacing = unit(2, "lines") ,
			# Change panel label position and font
			strip.text = element_text(
				hjust = 0,# alight title of panels to the left
				size = 12,						# Change font size
				face = "italic",				# Font style (bold, italic, etc.)
				color = "black"#,			 # Change color of the label
			#	family = "serif"			# Change font family (e.g., "sans", "serif", etc.)
			),
			plot.background = element_rect(color = 'white', fill = aesthetic$bg_color),
			panel.background = element_rect(fill = "white", color = "white"),
			panel.grid = element_blank(),
			panel.grid.major.x = element_line(linewidth = 0.1, color = "grey75"),
			plot.title = element_blank(),
			axis.text.x = element_markdown(size = 10),	# Apply markdown formatting to x labels
			axis.text.y = element_markdown(
				hjust = 0, 
				#margin = margin(l = 10),#text margin left
				#margin = margin(r = -1),#text margin right
				size=13
			),
			plot.margin = margin(6, 5, 5, 5)# top, right, bottom, and left margins.
		)
	)
	return(p)
}
