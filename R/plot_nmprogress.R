#' Plot NONMEM parameter estimation by iteration.
#'
#' \code{plot_nmprogress} returns a plot or set of plots showing the evolution of 
#' parameter estimates by iteration.
#'
#' @param fileName A NONMEM output file prefix, without extension (e.g. 'run315').
#'   The estimates are read from the '.ext' file beside it.
#' @param fileExt  The file extension for NONMEM output, set to '.lst' by default.
#' @param metric  What to show in the plot. Allowed options are 'est' (the actual 
#' estimate) or 'perc' (the percentage change in the estimated or OFV since estimation began). 
#' Default is 'perc'.
#' @param lineCol  Line color. Default is '#902C10'.
#' @param idlineCol  Color of the line at zero change (only drawn if the 'perc' metric is selected). Default is black.
#'
#' @return A set of plots.
#' 
#' @seealso NONMEM (\url{https://www.iconplc.com/solutions/technologies/nonmem})
#' 
#' @author Justin Wilkins, \email{justin.wilkins@@occams.com}
#' 
#' @examples
#' \dontrun{
#' plot_nmprogress("run315")
#' plot_nmprogress("run315", ".nmlst")
#' }
#'
#' @export

plot_nmprogress <- function(fileName, fileExt = ".lst", metric="perc",
                       lineCol = "#902C10", idlineCol="black") {
  if (length(metric) != 1 || !(metric %in% c("est", "perc"))) {
    stop("Please select a valid metric (est, perc).")
  }
  fileName <- paste(fileName, fileExt, sep = "")
  extFileName <-
    paste(sub("\\.\\w*$", "", fileName), ".ext", sep = "")
  if (!file.exists(extFileName)) {
    stop("Could not find the raw results file (", extFileName, ") for ", fileName, ".")
  }
  extData <- read_nm_multi_table(extFileName, simplify = FALSE)
  if (length(extData) > 1) {
    stop("More than one estimation step in ", extFileName, ". This is not currently supported.")
  }
  extData <- extData[[1]]

  pdata <- stats::reshape(extData, idvar = "ITERATION", direction="long", varying = list(names(extData)[2:(length(extData))]))
  pdata$Parameter <- rep(names(extData)[2:(length(extData))], each=nrow(extData))
  pdata <- pdata[pdata$ITERATION >=0,]
  pdata$Parameter <- ordered(pdata$Parameter, unique(pdata$Parameter))
  
  a1 <- split(pdata, pdata$Parameter)
  a2 <- lapply(a1, function(x) {
    x$percDelta <- (x$THETA1 - x$THETA1[1]) / x$THETA1[1] * 100
    x
  })
  a3 <- do.call(rbind, a2)
  pdata <- a3
  
  drawplot <- function(var1, var2, ylab) {
    ggplot(pdata, aes(!! sym(var1), !! sym(var2))) +
      geom_line(col=lineCol) +
      facet_wrap(~ Parameter, scales = "free_y") +
      scale_x_continuous("Iteration") +
      scale_y_continuous(ylab)
  }
  
  if(metric!="perc") {
    drawplot("ITERATION", "THETA1", "Estimated value")
  } else {
    drawplot("ITERATION", "percDelta", "Change from starting value (%)") +
      geom_hline(yintercept = 0, col = idlineCol, linetype = 2)
  }
}

