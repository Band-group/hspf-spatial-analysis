library( ggplot2 )
library( gridExtra )
library( dplyr )
library( viridis )
library( gridExtra )
library( argparse )
library( hspfspatial )

source( "code/figures/fig1_impl.R" )

parse_arguments <- function() {
	parser <- ArgumentParser( description = 'Create LD Extended Data figure' )
	parser$add_argument("--output", type = "character", help = "Output pdf filename", required = TRUE )
	parser$add_argument("--grid", type = "character", help = "Path to grid to use.", required = TRUE )
	parser$add_argument("--HbS_aggregated", type = "character", help = "Path to per-polygon aggregated HbS data", required = TRUE )
	parser$add_argument("--ld2way", type = "character", help = "Path to ld input file", required = TRUE )
	parser$add_argument("--ld3way", type = "character", help = "Path to 3-way ld input file, include '{area}' for area", required = TRUE )
	return( parser$parse_args() )
}

custom_round_sample_sizes <- function(x) {
	if (x < 100) {
		round(x, 0)
	} else if (x < 1000) {
		round(x, -1)
	} else if (x < 10000) {
		round(x, -2)
	} else {
		round(x, -3)
	}
}

args = parse_arguments()

HbS = load_HbS_mean( args$HbS_aggregated )
grid = readRDS( args$grid )
grid$grid = grid$centroid = NULL
grid = (
	tibble::as_tibble(grid)
	%>% select( polygon_id, country = SOVEREIGNT, continent = CONTINENT, subregion = SUBREGION )
)

ld2 = (
	readr::read_tsv( args$ld2way )
	%>% filter( locus == "Pfsa1xPfsa3" )
	%>% left_join(
		grid,
		by = "polygon_id"
	)
	%>% left_join(
		HbS %>% select( polygon_id, HbS, HbAS_or_SS ),
		by = "polygon_id"
	)
	%>% mutate(
		country = majority_country,
		dprime = `D++` / (`f++` - `f++`^2)
	)
)
palette = country.colours()
palette = palette[ names(palette) %in% ld2$country ]
ld2$country = factor( ld2$country, levels = names( palette ))
levels( ld2$country )[ which( levels( ld2$country ) == 'Democratic_Republic_of_the_Congo' )] = "DRC"
levels( ld2$country )[ which( levels( ld2$country ) == 'Democratic Republic of the Congo' )] = "DRC"
levels( ld2$country )[ which( levels( ld2$country ) == 'United Republic of Tanzania' )] = "Tanzania"
names(palette) = levels( ld2$country )

pfsizebreaks <- unique(sapply(exp(seq(0, log(max(ld2$N, na.rm = TRUE)), length.out = 6)), custom_round_sample_sizes))

lines2way = tibble(
	`f++` = seq( from = 0.02, to = 0.6, by = 0.01 )
) %>% mutate(
	`max_D` = `f++` - `f++`^2,
	`max_ratio` = 1 / `f++`
)

plots = list()
plots$D2way = (
	ggplot(
		data = ld2 %>% filter( N >= 25 )
#		data = ld2 %>% filter( N >= 25 )
	)
	+ geom_point( aes( x = `f++`, y = `D++`, fill = country, size = N ), shape = 21 )
	+ geom_line( data = lines2way, aes( x = `f++`, y = `max_D` ), linetype = 2 )
	+ theme_minimal()
	+ theme(
		axis.title.y = element_text( angle = 0, vjust = 0.5, hjust = 1 )
	)
	+ xlab( "1+ 3+ frequency" )
	+ ylab( "Obs. - exp.\n1+ 3+ frequency\n(D)")
	+ scale_fill_manual( values = palette )
	+ guides(
		fill = guide_legend( ncol = 2, size = 10 )
	)
	+ annotate(
		geom = "text",
		x = 0.615,
		y = 0.235,
		label = "Maximum\npossible LD",
		hjust = 0,
		size = 8,
		size.unit = "pt"
	)
	+ scale_size_continuous(
		range = c(1, 10),
		limits = c(0, max(pfsizebreaks) + 1),
		breaks = pfsizebreaks, name = "Pf+\nsample size",
		guide = guide_legend(override.aes = list(alpha = 1), order = 5)
	)
)

plots$ratio2way = (
	ggplot(
		data = ld2 %>% filter( N >= 25 )
#		data = ld2 %>% filter( N >= 25 )
	)
	+ geom_point( aes( x = `f++`, y = `f++` / (`f+.`*`f.+`), fill = country, size = N ), shape = 21 )
	+ scale_y_log10()
	+ geom_line( data = lines, aes( x = `f++`, y = `max_ratio` ), linetype = 2 )
	+ theme_minimal()
	+ theme(
		axis.title.y = element_text( angle = 0, vjust = 0.5, hjust = 1 )
	)
	+ xlab( "1+ 3+ frequency" )
	+ ylab( "LD (ratio)")
	+ scale_fill_manual( values = palette )
	+ guides(
		fill = guide_legend( ncol = 2, size = 10 )
	)
	+ annotate(
		geom = "text",
		x = 0.615,
		y = 0.235,
		label = "Maximum\npossible LD",
		hjust = 0,
		size = 8,
		size.unit = "pt"
	)
	+ scale_size_continuous(
		range = c(1, 10),
		limits = c(0, max(pfsizebreaks) + 1),
		breaks = pfsizebreaks, name = "Pf+\nsample size",
		guide = guide_legend(override.aes = list(alpha = 1), order = 5)
	)
)

plots$dprime_by_HbS = (
	ggplot(
		data = (
			ld2
			%>% filter( N >= 25 )
		)
#		data = ld2 %>% filter( N >= 25 )
	)
	+ geom_point( aes( x = `HbAS_or_SS`, y = `dprime`, fill = country, size = N ), shape = 21 )
	+ geom_smooth(
		aes( x = `HbAS_or_SS`, y = `dprime` ),
		method = "lm"
	)
	+ theme_minimal()
	+ theme(
		axis.title.y = element_text( angle = 0, vjust = 0.5, hjust = 1 )
	)
	+ xlab( "HbAS / SS frequency" )
	+ ylab( "Normalised\n1+ 3+\nLD (D')")
	+ scale_fill_manual( values = palette )
	+ guides(
		fill = guide_legend( ncol = 2, size = 10 )
	)
	+ scale_size_continuous(
		range = c(1, 10),
		limits = c(0, max(pfsizebreaks) + 1),
		breaks = pfsizebreaks, name = "Pf+\nsample size",
		guide = guide_legend(override.aes = list(alpha = 1), order = 5)
	)
)

plots$r2way = (
	ggplot(
		data = ld2 %>% filter( N >= 25 )
#		data = ld2 %>% filter( N >= 25 )
	)
	+ geom_point( aes( x = `f++`, y = `r++`, fill = country, size = N ), shape = 21 )
	+ theme_minimal()
	+ theme(
		axis.title.y = element_text( angle = 0, vjust = 0.5, hjust = 1 )
	)
	+ xlab( "1+ 3+ frequency" )
	+ ylab( "LD (r)")
	+ scale_fill_manual( values = palette )
	+ guides(
		fill = guide_legend( ncol = 2, size = 10 )
	)
	+ annotate(
		geom = "text",
		x = 0.615,
		y = 0.235,
		label = "Maximum\npossible LD",
		hjust = 0,
		size = 8,
		size.unit = "pt"
	)
	+ scale_size_continuous(
		range = c(1, 10),
		limits = c(0, max(pfsizebreaks) + 1),
		breaks = pfsizebreaks, name = "Pf+\nsample size",
		guide = guide_legend(override.aes = list(alpha = 1), order = 5)
	)
)

longform2 = (
	ld2[, c( "polygon_id", "country", "N", "f++", "HbAS_or_SS", "f-+", "f+-" )]
	%>% tidyr::pivot_longer(
		cols = !c( "polygon_id", "country", "HbAS_or_SS", "N", "f++" ),
		names_to = "genotype",
		values_to = "frequency"
	)
	%>% mutate(
		genotype = stringr::str_replace( genotype, "^f", "" )
	)
)

plots$f2way = (
	ggplot()
	+ geom_segment(
		data = ld2 %>% filter( N >= 25 ),
		aes(
			x = `f++`, xend = `f++`,
			y = `f-+`, yend = `f+-`
		),
		linewidth = 0.5,
		colour = rgb( 0, 0, 0, 0.2 )
	)
	+ geom_point(
		data = longform2 %>% filter( N >= 25 & genotype %in% c( "-+", "+-" ) ),
		aes( x = `f++`, y = `frequency`, shape = genotype, fill = country ),
		size = 2
	)
	+ theme_minimal()
	+ theme(
		axis.title.y = element_text( angle = 0, vjust = 0.5, hjust = 1 )
	)
	+ xlab( "1+ 3+ frequency" )
	+ ylab( "Genotype\nfrequency" )
	+ scale_colour_manual( values = palette )
	+ scale_fill_manual( values = palette )
	+ scale_shape_manual(
		values = c( 21, 22 )
	)
	+ guides(
		fill = guide_legend(
			ncol = 2,
			override.aes = list( shape = NA )
		),
		shape = guide_legend( position = "bottom" )
	)
)

#ggsave( plots$f2way, file = "tmp/ld_2way_frequencies.pdf", width = 10, height = 5 )

###

config = list(
	'waf' = list(
		locus = 'Pfsa1x4x3',
		genotype_label = "1+ 4+ 3+ frequency",
		panel_label = "West\nafrica"
	),
	'eaf' = list(
		locus = 'Pfsa1x2x3',
		genotype_label = "1+ 2+ 3+ frequency",
		panel_label = "East\nafrica"
	)
)

rdirichlet = function( n, alpha ) {
	result = matrix(
		NA,
		nrow = n,
		ncol = length(alpha)
	)
	for( i in 1:nrow(result)) {
		result[i,] = rgamma( n = length(alpha), shape = alpha, rate = 1 )
		result[i,] = result[i,] / sum(result[i,])
	}
	return( result )
}

`compute_max_Dm` = function( `f+++`, N = 10000 ) {
	samples = cbind(
		rdirichlet( N, c( 10, 1, 1, 1, 1, 1, 1 )) * ( 1 - `f+++` ),
		`f+++`
	)
	colnames(samples) = c(
		'---', '--+', '-+-', '-++',
		'+--', '+-+', '++-', '+++'
	)
	`f-..` = rowSums( samples[,1:4] )
	`f.-.` = rowSums( samples[,c(1,2,5,6)] )
	`f..-` = rowSums( samples[,c(1,3,5,7)] )
	Dm = samples[,1] - `f-..` * `f.-.` * `f..-`
	w = which.max(Dm)
	return(
		cbind(
			tibble::as_tibble(samples[w,,drop=F]),
			tibble::tibble( `D---` = Dm[w] )
		)
	)
}

for( area in c( 'eaf', 'waf' )) {
	relevant_locus = config[[area]]$locus
	ld3 = (
		readr::read_tsv( gsub( '{area}', area, args$ld3way, fixed = T ) )
		%>% filter( locus == relevant_locus )
		%>% left_join(
			HbS %>% select( polygon_id, HbS, HbAS_or_SS ),
			by = "polygon_id"
		)
		%>% mutate(
			country = majority_country
		)
	)

	longform3 = (
		ld3[, c( "polygon_id", "country", "N", "f+++", "HbAS_or_SS", grep( "^D[-+]*", colnames(ld3), value = T ))]
		%>% tidyr::pivot_longer(
			cols = !c( "polygon_id", "f+++", "HbAS_or_SS", "N", "country" ),
			names_to = "genotype",
			values_to = "D"
		)
		%>% mutate(
			genotype = stringr::str_replace( genotype, "^D", "" ),
			all3 = ifelse( genotype %in% c( '---', '+++' ), "yes", "no" )
		)
	)

	# For +++ genotypes, max D occurs when all + alleles are due to +++
	# D is f - f^3 in this case.
	# For --- genotypes, this is harder because the relationship between
	# f--- and D--- is decreasing when f--- > (1-sqrt(3)/3).
	# Consequently it's possible to obtain higher D with less-than-perfect LD.
	lines = tibble(
		`f+++` = seq( from = 0, to = 0.5, by = 0.01 )
	) %>% mutate(
		`f---` = 1 - `f+++`,
		`max_D_+++` = `f+++` - `f+++`^3,
		`perfect_LD_D_---` = `f---` - `f---`^3,
		`perfect_LD_D_++-` = 0 - `f+++`^2 * `f---`,
		`perfect_LD_D_+--` = 0 - `f+++` * `f---`^2
	)
	plots[[area]] = (
		ggplot(
			data = longform3 %>% filter( N >= 50 )
		)
		+ geom_point( aes( x = `f+++`, y = D, shape = genotype, fill = genotype, size = genotype, colour = country ) )
		+ geom_line(
			data = lines,
			aes( x = `f+++`, y = `max_D_+++`),
			linetype = 2
		)
		+ geom_line(
			data = lines,
			aes( x = `f+++`, y = `perfect_LD_D_---`),
			linetype = 3
		)
		+ theme_minimal()
		+ theme(
			axis.title.y = element_text( angle = 0, vjust = 0.5, hjust = 1 )
		)
		+ xlab( config[[area]]$genotype_label )
		+ ylab( "Obs. - exp.\nfrequency\n(D)")
		+ scale_colour_manual( values = palette )
		+ scale_fill_manual( values = c( rgb( 0, 0, 0, 0.5 ), rep( rgb( 0, 0, 0, 0.1 ), 6 ), rgb( 0, 0, 0, 0.5 ) ) )
		+ scale_size_manual( values = c( 3, rep( 1, 6 ), 3 ))
		+ scale_shape_manual(
			values = c(
				25,
				0, 1, 3, 5, 4, 8,
				24
			)
		)
		+ annotate(
			geom = "text",
			x = 0.01,
			y = 0.375,
			label = config[[area]]$panel_label,
			hjust = 0,
			vjust = 1
		)
	)
}

{
	border = theme(
		plot.background = element_blank(),
		axis.title.y = element_text( size = 10 )
	)
	theguides = guides( colour = "none", size = "none", fill = "none" )
	a = ggplotGrob( plots$D2way + border + theguides )
	b = ggplotGrob( plots$f2way + border + theguides )
	maxWidth = grid::unit.pmax( a$widths[2:5], b$widths[2:5] )
	a$widths[2:5] = b$widths[2:5] = maxWidth
	left = cowplot::plot_grid(
		plotlist = list( a, b ),
		ncol = 1,
		align = 'v'
	)
	right = cowplot::plot_grid(
		plotlist = list( ( plots$waf + border + theguides ), ( plots$eaf + border + theguides ) ),
		ncol = 1,
		align = 'v'
	)
	layout.m = matrix(
		c(
			NA, NA, NA, NA, NA, NA, NA,
			NA,  1, NA,  2, NA,  3, NA,
			NA,  1, NA,  2, NA,  3, NA,
			NA,  1, NA,  2, NA,  3, NA,
			NA, NA, NA, NA, NA, NA, NA
		),
		nrow = 5,
		byrow = T
	)
#	z = cowplot::plot_grid(
#		plotlist = list( left, plots$dprime_by_HbS + border + theguides, right ),
#		ncol = 3,
#		nrow = 1,
#		rel_widths = c( 1.4, 2, 1 )
#	)
	z = arrangeGrob(
		grobs = list(
			left,
			(
				plots$dprime_by_HbS + border + guides(
					fill = guide_legend( position = "bottom", size = 10, ncol = 3, title = NULL ),
					size = "none"
				) + theme(
					legend.key.size = unit( 1, "mm" ),
					legend.spacing.y = unit( 2, "mm" )
				)
			),
			right
		),
		layout_matrix = layout.m,
		widths = c(0.01, 1, 0.05, 1.3, 0.05, 1.3, 0.01 ),
		heights = c( 0.1, 1, 0.05, 1, 0.1 )
	)
	# fallback device if Cairo is not available
	safe_device <- if ("cairo_pdf" %in% capabilities()) cairo_pdf else pdf
	ggsave( z, filename = args$output, width = 12, height = 5, device = safe_device  )
	ggsave( z, filename = gsub( ".pdf", ".svg", args$output ), width = 12, height = 5, device = svglite::svglite  )
}

echo("++ End Fig1: plot HbS\n")
#END

