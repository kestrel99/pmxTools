#' Create a table of model parameter estimates from a NONMEM output object.
#'
#' @param x A NONMEM output object generated using \code{\link{read_nm}}.
#' @param thetaLabels A vector containing labels for THETA parameters.
#' @param omegaLabels A vector containing labels for OMEGA parameters.
#' @param sigmaLabels A vector containing labels for SIGMA parameters.
#' @param sigdig The desired number of significant digits to display.
#'
#' @return A data frame of NONMEM model parameter estimates, with relative
#'   standard errors, 95% confidence intervals and shrinkages. If the run has no
#'   standard errors (e.g. because it had no covariance step), `RSE` and `CI95`
#'   are `NA`, with a warning.
#' 
#' @seealso NONMEM (\url{https://www.iconplc.com/solutions/technologies/nonmem})
#' @author Justin Wilkins, \email{justin.wilkins@@occams.com}
#' 
#' @examples
#' \dontrun{
#'  nmOutput <- read_nm("run315.xml")
#'  estTab   <- get_est_table(nmOutput)
#' }
#'
#' @export

get_est_table <- function (x, thetaLabels = c(), omegaLabels = c(),
                           sigmaLabels = c(), sigdig = 3) {
  theta <- get_theta(x, sigdig = sigdig)
  omegaMatrix <- get_omega(x, sigdig = sigdig)
  sigmaMatrix <- get_sigma(x, sigdig = sigdig)

  # NONMEM reports standard errors only if the covariance step ran successfully
  hasSE <- has_standard_errors(x)
  if (hasSE) {
    thetarse <- get_theta(x, output = "rse", sigdig = sigdig)
    theta95ci <- get_theta(x, output = "95ci", sigdig = sigdig)
    omegaRSEMatrix <- get_omega(x, sigdig = sigdig, output = "rse")
    omega95CIMatrix <- get_omega(x, sigdig = sigdig, output = "95ci")
    sigmaRSEMatrix <- get_sigma(x, sigdig = sigdig, output = "rse")
    sigma95CIMatrix <- get_sigma(x, sigdig = sigdig, output = "95ci")
  } else {
    warning("No standard errors found (no successful covariance step?): RSE and CI95 will be NA.",
            call. = FALSE)
    # Same shapes as the estimates, with every value missing
    thetarse <- theta95ci <- replace(theta, TRUE, NA)
    omegaRSEMatrix <- omega95CIMatrix <- replace(omegaMatrix, TRUE, NA)
    sigmaRSEMatrix <- sigma95CIMatrix <- replace(sigmaMatrix, TRUE, NA)
  }
  
  omegaL <- c()
  omegaRSEL <- c()
  omega95CIL <- c()
  omegaLab <- c()
  
  for (n in 1:nrow(omegaMatrix)) {
    omegaL <- c(omegaL, omegaMatrix[n, 1:n])
    omegaRSEL <- c(omegaRSEL, omegaRSEMatrix[n, 1:n])
    omega95CIL <- c(omega95CIL, omega95CIMatrix[n, 1:n])
    omegaLab <- c(omegaLab, paste("OM", n, ",", 1:n, sep = ""))
  }
  sigmaL <- c()
  sigmaRSEL <- c()
  sigma95CIL <- c()
  sigmaLab <- c()
  for (n in 1:nrow(sigmaMatrix)) {
    sigmaL <- c(sigmaL, sigmaMatrix[n, 1:n])
    sigmaRSEL <- c(sigmaRSEL, sigmaRSEMatrix[n, 1:n])
    sigma95CIL <- c(sigma95CIL, sigma95CIMatrix[n, 1:n])
    sigmaLab <- c(sigmaLab, paste("SI", n, ",", 1:n, sep = ""))
  }
  labCol <- paste("THETA", 1:length(theta), sep = "")
  if (length(thetaLabels) == length(theta)) {
    labCol <- thetaLabels
  }
  idxOmegaDiag <- c()
  for (n in 1:nrow(omegaMatrix)) {
    idxOmegaDiag <- c(idxOmegaDiag, sum(1:n))
  }
  idxOmegaOffDiag <- setdiff(1:length(omegaL), idxOmegaDiag)
  if (length(omegaLabels) == nrow(omegaMatrix)) {
    omegaLab[idxOmegaDiag] <- omegaLabels
  } else {
    omegaLab[idxOmegaDiag] <- paste("OMEGA", 1:nrow(omegaMatrix), 
                                    sep = "")
  }
  labCol <- c(labCol, omegaLab)
  idxSigmaDiag <- c()
  for (n in 1:nrow(sigmaMatrix)) {
    idxSigmaDiag <- c(idxSigmaDiag, sum(1:n))
  }
  idxSigmaOffDiag <- setdiff(1:length(sigmaL), idxSigmaDiag)
  if (length(sigmaLabels) == nrow(sigmaMatrix)) {
    sigmaLab[idxSigmaDiag] <- sigmaLabels
  } else {
    sigmaLab[idxSigmaDiag] <- paste("SIGMA", 1:nrow(sigmaMatrix), 
                                    sep = "")
  }
  labCol <- c(labCol, sigmaLab)
  estCol <- c(as.numeric(theta), as.numeric(omegaL), as.numeric(sigmaL))
  rseCol <- c(as.numeric(thetarse), as.numeric(omegaRSEL), 
              as.numeric(sigmaRSEL))
  CI95Col <- c(as.character(theta95ci), as.character(omega95CIL), 
               as.character(sigma95CIL))
  shrEta <- rep("-", times = length(omegaL))
  shrEta[idxOmegaDiag] <- as.numeric(get_shrinkage(x, sigdig = sigdig))
  
  shrEps <- as.numeric(get_shrinkage(x, 
                                     output = "epsilon", sigdig = sigdig))
  if(length(sigmaL>1)) {
    shrEps <- rep("-", times = length(sigmaL))
    shrEps[idxSigmaDiag] <- as.numeric(get_shrinkage(x, output="epsilon", sigdig = sigdig))      
  }
  
  shrCol <- c(rep("-", times = length(theta)), shrEta, shrEps)
  out <- data.frame(Parameter = labCol, Estimate = estCol, 
                    RSE = rseCol, CI95 = CI95Col, Shrinkage = shrCol)
  out$CI95[out$CI95=="NA-NA"] <- NA
  out
  
}

# Does the last estimation step of a read_nm() object include standard errors
# for every parameter type?
has_standard_errors <- function(x) {
  est <- x$nonmem$problem[[find_estimation(x)]]
  all(lengths(est[c("thetase", "omegase", "sigmase")]) > 0)
}

# Give a read_nm() estimation step `NA` standard errors where it has none, in
# the same layout as the estimates. `type` is "theta", "omega" or "sigma";
# `output` is the output requested, which decides whether a warning is needed.
fill_missing_se <- function(est, type, output) {
  for (suffix in c("se", "cse")) {
    element <- paste0(type, suffix)
    if (length(est[[element]]) > 0) next
    needed <- if (suffix == "cse") "cse" else c("se", "rse", "95ci", "all")
    if (output %in% needed) {
      warning("No standard errors found for ", toupper(type), " (no successful covariance step?): ",
              "values that depend on them will be NA.", call. = FALSE)
    }
    est[[element]] <- rapply(est[[type]], function(v) NA_character_, how = "replace")
  }
  est
}
