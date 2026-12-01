#' Compute medians of rows of a matrix
#'
#' @description
#' Compute medians of rows of a matrix
#'
#' @param m A matrix of numbers
#'
#' @return A vector with the medians of each row
#'
#' @export
rowMedians <- function(m) {
	sapply(1:nrow(m), function(i) median(m[i, ]))
}
