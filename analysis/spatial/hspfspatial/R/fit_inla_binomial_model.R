#' Build the mesh, SPDE, INLA stack, and formula and fit a binomial spatial model.
#'
#' @description
#' Build the mesh, SPDE, INLA stack, and formula and fit a binomial spatial model.
#'
#' @param xyt Spatial observation data.
#'
#' @param extpoly Polygon defining the external mesh boundary.
#'
#' @param prior List containing prior settings used to construct the SPDE/model.
#'
#' @param covariate Optional data frame of model covariates.
#'
#' @param verbose Logical; whether to print progress messages.
#'
#' @return A list containing the prior specification, mesh, projection matrix, and fitted INLA model.@
#'
#' @export
#'
fit_inla_binomial_model <- function(
    xyt,
    extpoly,
    prior,
    covariate = NULL,
    iid = FALSE,
    verbose = FALSE
) {
    # 1. Mesh building
    mymesh <- makemesh( xyt, extpoly, boundary = TRUE)

    # 2. Define RINLA objects
    # spde, iset, A matrix objects
    # message( "++ Fitting spatial model with prior parameters:" )
    # print( HbS.priors[1,] )

    spde <- makespde( mymesh, prior = prior )

    if( verbose ) message( "++ Creating data-to-mesh map..." )
    A = INLA::inla.spde.make.A(
        mesh = mymesh,
        loc = as.matrix( sf::st_coordinates( xyt ))
    );
    if( verbose ) message( sprintf( "++ Dimensions of data and mesh mapping are: %d, and %d x %d.", nrow(xyt), dim(A)[1], dim(A)[2] ))
    if( verbose ) message( "++ Creating SPDE object..." )

    if ('Pfsanonref' %in% colnames(xyt)) {
        Y = round( xyt$Pfsanonref, 0 )
        N = round( xyt$Pfsanonref+xyt$Pfsaref, 0 )
    } else {
        Y = round( xyt$S, 0 )
        N = round( xyt$N, 0 )
    }
    if( iid ) {
        xyt$iid = 1:nrow(xyt)
        stk <- makeinlastack.binomial(
            Y = Y,
            n = N,
            A = A,
            spde = spde,
            covariate = covariate,
            iid = 1:nrow(xyt)
        ) #if covariate [dataframe], add ",covariate=..."
        #print( summary(stk))
    } else {
        stk <- makeinlastack.binomial(
            Y = Y,
            n = N,
            A = A,
            spde = spde,
            covariate = covariate
        ) #if covariate [dataframe], add ",covariate=..."
    }
        myformula <- makeinlaformula( covariate = covariate, iid ) #add covariate [dataframe] argument if you want covariates
        modelfit <- runinla.binomial(
        myformula,
        stk,
        spde,
        n=N,
        intercept.prec = prior$intercept.prec,
        covariate.prec = prior$covariate.prec
    )#by default: [covariate.prec=0.001]; [intercept.prec=0.0]
    return(
        list(
            prior = prior,
            mesh = mymesh,
            A = A,
            fit = modelfit
        )
    )
}
