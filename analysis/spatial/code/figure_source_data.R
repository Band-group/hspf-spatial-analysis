library( 'writexl' )
library( dplyr )

grid = readRDS( "output/grids/grid-type=hexagon-size=1-area=global.rds" )
grid$centroid = grid$grid = NULL

hbs = readr::read_tsv( "output/HbS/fixed-r0=25.0-sigma0=0.6-fc=none/aggregated/grid-type=hexagon-size=1-area=global.tsv" )
hbs = hbs[, c(1:3,7:106)]
hbs$posterior_mean = rowMeans( hbs[, grep( "posterior_sample", colnames( hbs ))] )
hbs = (
	hbs
	%>% left_join( grid %>% select( polygon_id, continent = CONTINENT ), by = "polygon_id" )
)
hbs = hbs[, c(1:3,105,104,4:103)]

pf = (
	readr::read_tsv( "output/pf=pf8-version/pf/aggregated/grid-type=hexagon-size=1-area=global.tsv" )
	%>% filter( locus %in% sprintf( "Pfsa%d", 1: 4))
	%>% left_join(
		hbs %>% select( polygon_id, posterior_mean ),
		by = "polygon_id"
	)
	%>% left_join( grid %>% select( polygon_id, continent = CONTINENT ), by = "polygon_id" )
	%>% select(
		polygon_id,
		longitude,
		latitude,
		continent,
		locus,
		source_country_counts,
		majority_country,
		datatype_counts,
		majority_datatype,
		sources,
		sites,
		`Pfsa-`,
		mixed,
		`Pfsa+`,
		missing,
		hbs_posterior_mean = posterior_mean
	)
)

writexl::write_xlsx(
	list(
		fig1_b = hbs,
		`fig1_c-e` = pf
	),
	path = "output/paper/figure_1_source_data.xlsx"
)


piel = (
	readr::read_tsv( "output/HbS_vs_piel/grid-type=hexagon-size=1-area=global/fixed-r0=25.0-sigma0=0.6-fc=none_vs_piel.tsv.gz" )
	%>% select(
		polygon_id,
		country   = SOVEREIGNT,
		continent = CONTINENT,
		observed_A = survey_A, observed_S = survey_S,
		observed_S_frequency = survey_S_frequency,
		model = hbs_fit,
		piel = piel_et_al
	)
)
writexl::write_xlsx(
	list(
		ED_fig2 = piel,
		ED_fig3 = (
			readr::read_tsv( "output/pf=pf8-version/pf/aggregated/grid-type=hexagon-size=1-area=global.tsv" )
			%>% filter( locus == 'Pfsa1' )
			%>% left_join(
				hbs %>% select( polygon_id, posterior_mean ),
				by = "polygon_id"
			)
			%>% left_join( grid %>% select( polygon_id, continent = CONTINENT ), by = "polygon_id" )
			%>% filter( continent == 'Africa' )
			%>% select(
				polygon_id, majority_country, `Pfsa-`, `mixed`, `Pfsa+`, `missing`, has_at_least_10_reads, `Pfsa+_freq_by_read_counts`, hbs_posterior_mean = posterior_mean
			)
		)
	),
	path = "output/paper/figure_ED2_source_data.xlsx"
)

## Temporal figure

writexl::write_xlsx(
	(
		readr::read_tsv( "output/pf=pf8-version/pf/aggregated/grid-type=hexagon-size=1-area=africa-by=year-source.tsv" )
		%>% filter( locus %in% sprintf( "Pfsa%d", 1:4 ))
		%>% select(
			polygon_id,
			longitude,
			latitude,
			locus,
			majority_country,
			sources,
			year,
			`Pfsa-`,
			`mixed`,
			`Pfsa+`
		)
	),
	path = "output/paper/figure_ED7_source_data.xlsx"
)

compute_pvalue = function( `--`, `-+`, `+-`, `++` ) {
	sapply( 1:length(`--`), function(i) {
		M = matrix( c( `--`[i], `-+`[i], `+-`[i], `++`[i] ), nrow = 2, byrow = 2 )
		fisher.test(M)$p.value
	})
}

# LD figure
ld_loci = c(
	'Pfsa1xPfsa2', 'Pfsa1xPfsa3', 'Pfsa1xPfsa4',
	'Pfsa2xPfsa3', 'Pfsa2xPfsa4',
	'Pfsa3xPfsa4',
	'CRTxPfsa1', 'CRTxPfsa2', 'CRTxPfsa3', 'CRTxPfsa4',
	'AAT1xPfsa1', 'AAT1xPfsa2', 'AAT1xPfsa3', 'AAT1xPfsa4',
	'AAT1xCRT'
)
writexl::write_xlsx(
	list(
		`ED fig8a-c` = (
			dplyr::bind_rows(
				readr::read_tsv( "output/pf=pf8-version/pf/aggregated/grid-type=hexagon-size=1-area=africa-ld-by=none.tsv" )
				%>% mutate( year = 'all' ),
				readr::read_tsv( "output/pf=pf8-version/pf/aggregated/grid-type=hexagon-size=1-area=africa-ld-by=year.tsv" )
				%>% mutate( year = sprintf( "%d", year ))
			)
			%>% select(
				polygon_id,
				longitude, latitude,
				locus,
				year,
				source_country_counts,
				majority_country,
				`--`,
				`-+`,
				`+-`,
				`++`,
				`mixed`,
				`N`,
				`D++`,
				`r++`
			)
			%>% mutate(
				p_value = compute_pvalue( `--`, `-+`, `+-`, `++` )
			)
			%>% filter( locus %in% ld_loci )
			%>% mutate( locus = factor( locus, levels = ld_loci ))
			%>% arrange( locus, polygon_id, year )
		),
		`ED fig8d-e` = (
			dplyr::bind_rows(
				cbind( readr::read_tsv( "output/pf=pf8-version/pf/aggregated/grid-type=hexagon-size=1-area=waf-3wayld-by=none.tsv" ), area = "West africa" ),
				cbind( readr::read_tsv( "output/pf=pf8-version/pf/aggregated/grid-type=hexagon-size=1-area=eaf-3wayld-by=none.tsv" ), area = "East africa" )
			)
			%>% filter(
				(locus == "Pfsa1x4x3" & area == "West africa")
				| (locus == "Pfsa1x2x3" & area == "East africa")
			)
			%>% select(
				polygon_id,
				longitude, latitude,
				area,
				locus,
				majority_country,
				`---`,
				`--+`,
				`-+-`,
				`-++`,
				`+--`,
				`+-+`,
				`++-`,
				`+++`,
				`D---`,
				`D--+`,
				`D-+-`,
				`D-++`,
				`D+--`,
				`D+-+`,
				`D++-`,
				`D+++`
			)
		)
	),
	path = "output/paper/figure_ED8_source_data.xlsx"
)
