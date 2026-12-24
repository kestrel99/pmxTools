#' Format a number with the correct number of significant digits and trailing zeroes.
#'
#' @param x A vector of numeric values.
#' @param digits The number of significant digits values should have (defaults to 3).
#' 
#' @return A character vector of formatted numbers, with missing values as "-".
#' 
#' @author Justin Wilkins, \email{justin.wilkins@@occams.com}
#' 
#' @examples
#' fmt_signif(c(36.44, 0.0002, 3336.7), digits=3)
#'
#' @export

fmt_signif <- function(x, digits=3) {
  missing <- is.na(x)
  x[missing] <- 0
  x <- signif(x, digits)
  om <- floor(log10(abs(x)))
  om[is.infinite(om)] <- 0
  dp <- digits - om - 1
  dp[which(dp<0)] <- 0
  
  x <- sprintf(paste("%.",dp, "f", sep=""), x)
  x[missing] <- "-"
  return(x)
}