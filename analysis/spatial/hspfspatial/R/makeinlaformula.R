#' Construct the model formula for an INLA spatial model with optional covariates.
#'
#' @description
#' Construct the model formula for an INLA spatial model with optional covariates.
#'
#' @param covariate Optional data frame of model covariates.
#'
#' @return The result produced by the function.@
#'
#' @export
#'
makeinlaformula <- function (covariate = NULL, iid = FALSE) 
{
    if (!is.null(covariate)) {
        myformula0 <- paste("Y ~ -1 + z.intercept + f(z.field, model = spde)")
        myformula <- myformula0
        for (i in 1:length(colnames(covariate))) {
            classcov <- class(covariate[, i])
            covname <- ifelse(classcov == "factor", paste0("f(", 
                colnames(covariate)[i], ", model = \"linear\")"), 
                colnames(covariate)[i])
            myformula <- paste(myformula, covname, sep = " + ")
        }
    }
    else {
        myformula <- paste("Y ~ -1 + z.intercept + f(z.field, model = spde)")
    }
    if( iid ) {
        myformula = sprintf( '%s + f(iid, model="iid")', myformula )
    }
    return(formula(myformula))
}
