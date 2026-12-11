#' Extract problem and estimation information from a NONMEM output object.
#'
#' @param x A NONMEM output object generated using \code{\link{read_nm}}.
#' @param sigdig Specifies the number of significant digits to be provided (default=6).
#' @param est.step Specifies which estimation step to return parameters from (default is the last).
#' 
#' @return A list with elements \code{prob_title}, \code{prog_info},
#'   \code{lic_info}, \code{prob_times} (data frame of start and stop times, with
#'   elapsed time and CPU time in seconds), \code{prob_info} (data frame of data set and model dimensions) and
#'   \code{est_info} (data frame of estimation results for \code{est.step}).
#'
#' @seealso NONMEM (\url{https://www.iconplc.com/solutions/technologies/nonmem})
#'
#' @examples
#' \dontrun{
#'  nmOutput <- read_nm("run315.xml")
#'  probInfo <- get_probinfo(nmOutput)
#' }
#'
#' @export

get_probinfo <- function(x, sigdig=6, est.step=NULL){
  
  ## estimation options as a dataframe
  ind_est <- find_estimation(x, est.step)
  
  ## problem options as a dataframe - 61 columns with information
  prob_options <- data.frame(attributes(x$nonmem$problem$problem_options), stringsAsFactors = F)
  
  ## Get the most important information only
  ## (OMEGA and SIGMA are counted from the estimates: NONMEM's dimension attributes
  ## differ between diagonal and block matrices)
  ## Get the 'important' problem info only and rename columns to end user friendly names
  prob_info <- data.frame(nRecords = ifelse(sum(match(names(prob_options),"data_nrec"), na.rm = T) == 1, as.numeric(prob_options$data_nrec), NA),
                          nOBS = ifelse(sum(match(names(prob_options),"data_nobs"), na.rm = T) == 1, as.numeric(prob_options$data_nobs), NA),
                          nIND = ifelse(sum(match(names(prob_options),"data_nind"), na.rm = T) == 1, as.numeric(prob_options$data_nind), NA),
                          nTHETA = ifelse(sum(match(names(prob_options),"nthetat"), na.rm = T) == 1, as.numeric(prob_options$nthetat), NA),
                          nOMEGA = length(x$nonmem$problem[[ind_est]]$omega),
                          nSIGMA = length(x$nonmem$problem[[ind_est]]$sigma),
                          COV_STEP_OMITTED = ifelse(prob_options$cov_omitted == 'no', 'NO', 'YES'),
                          COV_MATRIX = ifelse(sum(match(names(prob_options),"cov_matrix"), na.rm = T) == 1, prob_options$cov_matrix, NA))
  
  
  ## Info in parallel_est, table_series, estimation_options, estimation_information,
  ## monitor, termination_* (except termination_status), covariance*, covariance_*, invcovariance,
  ## correlation, eigenvalues is not used
  est_info <- data.frame(final_objective_function = signif(as.numeric(unlist(x$nonmem$problem[[ind_est]]$final_objective_function)), sigdig),
                         estimation_method = unlist(x$nonmem$problem[[ind_est]]$estimation_method),
                         estimation_title = unlist(x$nonmem$problem[[ind_est]]$estimation_title),
                         estimation_elapsed_time = unlist(x$nonmem$problem[[ind_est]]$estimation_elapsed_time),
                         termination_status = ifelse(as.numeric(unlist(x$nonmem$problem[[ind_est]]$termination_status))== 0,"SUCCESSFUL","TERMINATED"),
                         condition_number=NA)
  
  if(!is.null(x$nonmem$problem[[ind_est]]$eigenvalues)) {
    est_info$condition_number = ifelse(min(as.numeric(unlist(x$nonmem$problem[[ind_est]]$eigenvalues))) != 0, 
                                       signif(abs(max(as.numeric(unlist(x$nonmem$problem[[ind_est]]$eigenvalues))))/abs(min(as.numeric(unlist(x$nonmem$problem[[ind_est]]$eigenvalues)))), sigdig),
                                       Inf)   ## ratio of absolute max and min eigenvalues
  }
  
 
  ## license information
  licInfo <- unlist(x$nonmem$license_information)
  
  ## program information
  progInfo <- unlist(x$nonmem$program_information)
  
  ## Problem Title
  probTitle <- unlist(x$nonmem$problem$problem_title)
  
  ## Problem Start time, stop time, elapsed time and CPU time (in seconds)
  dateTime <- function(x) as.POSIXct(x, format = "%Y-%m-%dT%H:%M:%OS", tz = "UTC")
  elapsed <- difftime(dateTime(unlist(x$stop_datetime)), dateTime(unlist(x$start_datetime)), units = "secs")
  probTimes <- data.frame(startTime = unlist(x$start_datetime),
                          stopTime = unlist(x$stop_datetime),
                          elapsedTime = signif(as.numeric(elapsed), sigdig),
                          cpuTime = signif(as.numeric(unlist(x$total_cputime)), sigdig))
  
  ## nmtran - NOT USED
  # nmtran <- unlist(x$nmtran)
  
  ## control_stream - NOT USED
  # control_stream <- unlist(x$control_stream)
  
  out <- list()
  
  out$prob_title <- probTitle
  out$prog_info <- progInfo
  out$lic_info <- licInfo
  out$prob_times <- probTimes
  out$prob_info <- prob_info
  out$est_info <- est_info
  
  out
  
}