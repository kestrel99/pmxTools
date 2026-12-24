#' Calculate the area under the curve (AUC) for each subject over the time interval for dependent variables (\code{dv}) using the trapezoidal rule.
#'
#' @param data A data frame.
#' @param time A string containing the name of the chronologically ordered time variable in \code{data}.
#' @param id A string containing the name of the ID column (defining subject level data) in \code{data}.
#' @param dv A string containing the name of the dependent variable column in \code{data}.
#'
#' @return A data frame containing one AUC value for every subject as defined by \code{id}.
#'
#' Based on the \code{AUC} function originally written by Leonid Gibiansky in package MIfuns 5.1, from Metrum Institute.
#'
#' @author Leonid Gibiansky, \email{lgibiansky@@quantpharm.com}
#' @references \url{https://code.google.com/archive/p/mifuns/}
#'
#' @examples
#' dat <- data.frame(ID = rep(1:2, each = 4), TIME = rep(c(0, 1, 2, 4), 2),
#'                   DV = c(0, 10, 6, 2, 0, 8, 5, 1))
#' get_auc(dat)
#'
#' @importFrom magrittr `%>%`
#' @importFrom dplyr group_by_at
#' @export

get_auc <- function (data, time = "TIME", id = "ID", dv = "DV")
{
  auc_sub <- function(data) {
    data <- data[order(data[[id]], data[[time]]), ]
    # Each record but a subject's first closes a trapezoid with the one before
    # it. Records at the same time keep their order and add no area.
    end <- which(duplicated(data[[id]]))
    start <- end - 1
    area <- (data[[time]][end] - data[[time]][start]) *
      (data[[dv]][end] + data[[dv]][start]) / 2
    AUC <- stats::aggregate.data.frame(area, by = list(data[[id]][end]),
                                FUN = sum)
    names(AUC) <- c(id, "AUC")
    return(AUC)
  }
  data %>% dplyr::group_by_at(id) %>% auc_sub()
}

