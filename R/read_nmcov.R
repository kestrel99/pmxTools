#' Read in the NONMEM variance-covariance matrix.
#'
#' @inheritParams read_nm_all
#' @param fileName Root filename for the NONMEM run (e.g. "run315").
#'
#' @details This function reads the ".cov" NONMEM output table.
#'
#' @return A symmetrical variance-covariance matrix covering all model
#'   parameters, a list of them if the file holds more than one table, or
#'   \code{NULL}, with a warning, if the file is missing.
#'
#' @seealso NONMEM (\url{https://www.iconplc.com/solutions/technologies/nonmem})
#' @author Justin Wilkins, \email{justin.wilkins@@occams.com}
#' 
#' @examples
#' \dontrun{
#' nmVcov <- read_nmcov("run315")
#' }
#' @family NONMEM reading
#' @export
read_nmcov <- function(fileName, quiet=FALSE, directory=NULL, ...) {
  fileName_read <- check_file_exists(fileName, ".cov", directory=directory)
  if (is.null(fileName_read)) {
    warning("Could not find file: ", fileName)
    return(NULL)
  } else {
    if (!quiet) {
      message("Reading ", fileName_read)
    }
    ret <-
      lapply(
        X=read_nm_multi_table(fileName=fileName_read, row.names=1, check.names=FALSE, simplify=FALSE),
        FUN=as.matrix
      )
    if (length(ret) == 1) {
      ret <- ret[[1]]
    }
    ret
  }
}
