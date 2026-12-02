#' Fit hspf model using TMB
#'
#' @description
#' Fit hspf model using TMB
#'
#' @return A TMB fit object
#'
#' @export
# 
fit_hspf <- function(
	tmb_obj,
	control = list(
		eval.max = 1000,
		iter.max = 1000
	)
) {
	fit <- tryCatch(
    {
      nlminb(
        tmb_obj$par,
        tmb_obj$fn,
        tmb_obj$gr,
        control = control
      )
    },
    error = function(e) {
      num_obs <- if (!is.null(tmb_obj$data)) nrow(tmb_obj$data) else NA  # Extract number of observations
      num_params <- length(tmb_obj$par)  # Extract number of parameters
	  message("\n++BYM-tmb.R fitting issue\n")
      message(sprintf("\nnlminb failed with error: %s", e$message))
      message(sprintf("\nNumber of observations: %s", ifelse(is.na(num_obs), "Unknown", num_obs)))
      message(sprintf("\nNumber of parameters: %d", num_params))
      message("\n nlminb failed so switching to optim with BFGS method.\n")
      optim(
        par = tmb_obj$par,
        fn = tmb_obj$fn,
        gr = tmb_obj$gr,
        method = "BFGS",
        control = list(maxit = control$iter.max)
      )
    }
  )

#	report <- sdreport(tmb_obj)
	report <- sdreport( tmb_obj, getReportCovariance=FALSE )

	estimates = (
		tibble::rownames_to_column(
			as.data.frame(
				summary(report, "fixed")
			),
			"parameter"
		)
		%>% mutate( mean = Estimate, sd = `Std. Error` )
		%>% select( parameter, mean, sd )
		%>% mutate(
			`0.025quant` = mean - 1.96*sd,
			`0.5quant` = mean,
			`0.975quant`= mean + 1.96*sd,
			`mode` = mean
		)
	)
	return(
		list(
			fit = fit,
			estimates = estimates,
			report = report
		)
	)
}
