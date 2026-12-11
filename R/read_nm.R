#' Read NONMEM 7.2+ output into a list of lists.
#'
#' @inheritParams read_nm_all
#' @param fileName A NONMEM XML output file (e.g. "run315.xml"). The extension
#'   can be left out, and if another of the run's files is given (e.g.
#'   "run315.lst"), the XML file beside it is read.
#'
#' @return A list of lists corresponding to a NONMEM output object, or
#'   \code{NULL}, with a warning, if the file is missing or is not valid XML.
#'
#' @details NONMEM copies the control stream into its XML output, which it labels
#'   as ASCII. Files containing other characters (e.g. in comments) are read as
#'   UTF-8 if they are valid UTF-8, and as Latin-1 otherwise. Control characters,
#'   which are not allowed in XML, are dropped.
#'
#'   A file from a run that is still in progress, or was interrupted, is usually
#'   incomplete and cannot be read. \code{\link{read_nmext}} and
#'   \code{\link{read_nmcov}} may be able to read the run's estimates and
#'   covariance matrix from its other output files.
#'
#'   If the run has more than one \code{$PROBLEM}, the \code{get_*()} functions
#'   report the first only, and \code{read_nm} gives a warning.
#' 
#' @seealso NONMEM (\url{https://www.iconplc.com/solutions/technologies/nonmem})
#' 
#' @author Justin Wilkins, \email{justin.wilkins@@occams.com}
#' 
#' @examples
#' \dontrun{
#' nmOutput <- read_nm("run315.xml")
#' }
#' @family NONMEM reading
#' @export
#' @importFrom xml2 read_xml as_list
read_nm <- function(fileName, directory=NULL, quiet=FALSE, ...) {

  fileName_read <- find_nm_xml(fileName, directory=directory)

  if (is.null(fileName_read)) {
    warning("Could not find file: ", fileName)
    return(NULL)
  }
  
  if (!quiet) {
    message("Reading ", fileName_read)
  }
  
  fileContents <- read_nm_bytes(fileName_read)

  # Parse the document itself rather than checking its last line: a truncated
  # file (e.g. from a run still in progress) fails to parse, while trailing
  # whitespace and either line ending are valid XML.
  nmFile <- tryCatch(
    parse_nm_xml(fileContents),
    error = function(e) {
      reason <- gsub("[[:space:]]+", " ", trimws(conditionMessage(e)))
      hint <- if (grepl("^[[:space:]]*[^<[:space:]]", rawToChar(fileContents), useBytes = TRUE)) {
        "read_nm() needs the run's .xml file."
      } else {
        paste("The file may be incomplete, if the run is still in progress or was interrupted.",
              "read_nmext() and read_nmcov() may be able to read its other output files.")
      }
      warning("Invalid XML: ", fileName_read, " (", reason, "). ", hint, call. = FALSE)
      NULL
    }
  )
  if (is.null(nmFile)) {
    return(NULL)
  }
  if (xml2::xml_name(nmFile) != "output") {
    warning("Invalid XML: ", fileName_read, " (root element is not <nm:output>)", call. = FALSE)
    return(NULL)
  }
  out <- xml2::as_list(nmFile)$output
  problems <- sum(names(out$nonmem) == "problem")
  if (problems > 1) {
    warning(fileName_read, " contains ", problems, " $PROBLEMs. ",
            "The get_*() functions report only the first.", call. = FALSE)
  }
  out
}

# Find the XML output of a run, given its path with or without the extension,
# or that of another of the run's files. Returns NULL if there is none.
find_nm_xml <- function(fileName, directory = NULL) {
  found <- check_file_exists(fileName = fileName, ext = ".xml", directory = directory)
  given <- if (is.null(directory)) fileName else file.path(directory, fileName)
  other_files <- "\\.(lst|res|out|mod|ctl|ext|cov|cor|coi|phi|shk|grd)$"
  if (grepl(other_files, given, ignore.case = TRUE)) {
    xml <- sub(other_files, ".xml", given, ignore.case = TRUE)
    if (!identical(found, paste0(given, ".xml")) && file.exists(xml) && !dir.exists(xml)) return(xml)
  }
  found
}

# The contents of a file, without the control characters that XML does not
# allow. The file is read here, and not by xml2, because on Windows xml2 keeps
# files it fails to parse locked (https://github.com/r-lib/xml2/issues/376).
read_nm_bytes <- function(path) {
  # gzfile() also reads uncompressed files
  con <- gzfile(path, "rb")
  on.exit(close(con))
  chunks <- list()
  while (length(chunk <- readBin(con, "raw", n = 2^20)) > 0) {
    chunks[[length(chunks) + 1]] <- chunk
  }
  bytes <- if (length(chunks) > 0) do.call(c, chunks) else raw(0)
  code <- as.integer(bytes)
  bytes[code >= 32 | code == 9 | code == 10 | code == 13]
}

# Parse the contents of an XML file by the encoding it is really in: NONMEM
# declares ASCII, whatever characters the control stream contains.
parse_nm_xml <- function(bytes) {
  encoding <- if (validUTF8(rawToChar(bytes))) "UTF-8" else "ISO-8859-1"
  xml2::read_xml(bytes, encoding = encoding)
}

# Position, in the first problem of a read_nm() object, of the estimation step
# that a get_*() function reports: `est.step`, or the last if that is NULL.
# `needs` names a result that the step must have, e.g. "theta".
find_estimation <- function(x, est.step = NULL, needs = NULL) {
  if (is.null(x)) {
    stop("`x` is NULL, which read_nm() returns, with a warning, when it cannot read a file.", call. = FALSE)
  }
  if (!is.list(x) || !is.list(x$nonmem) || !is.list(x$nonmem$problem)) {
    stop("`x` is not a NONMEM output object from read_nm().", call. = FALSE)
  }
  steps <- which(names(x$nonmem$problem) == "estimation")
  n <- length(steps)
  if (n == 0) {
    stop("The NONMEM run has no results from an estimation step.", call. = FALSE)
  }
  if (is.null(est.step)) est.step <- n
  if (!is.numeric(est.step) || length(est.step) != 1 || !est.step %in% seq_len(n)) {
    stop("`est.step` must be ", if (n > 1) "a whole number from 1 to ", n, ": the NONMEM run has ", n,
         " estimation step", if (n > 1) "s", ".", call. = FALSE)
  }
  if (!is.null(needs) && length(x$nonmem$problem[[steps[est.step]]][[needs]]) == 0) {
    stop("The NONMEM run has no ", toupper(needs), " estimates for estimation step ", est.step, ".", call. = FALSE)
  }
  steps[est.step]
}
