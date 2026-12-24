# Columns to summarize and their labels, from `fields` (a named vector of
# labels, possibly with some elements unnamed) or, in the deprecated form, an
# unnamed vector of columns with their labels in `names`. An element without a
# name gives its value as both column and label; a missing label is replaced by
# the column name.
#' @noRd
parse_fields <- function(fields, names = NULL) {
  fields <- unlist(fields)
  cols <- base::names(fields)
  if (!is.null(cols) && any(!is.na(cols) & cols != "")) {
    if (!is.null(names)) {
      warning("Both 'fields' and 'names' provided: using the labels in 'fields' and ignoring 'names'.",
              call. = FALSE)
    }
    labels <- as.character(fields)
    unnamed <- is.na(cols) | cols == ""
    cols[unnamed] <- labels[unnamed]
  } else {
    if (is.null(names)) {
      stop("When 'fields' is unnamed, 'names' must be provided", call. = FALSE)
    }
    cols <- as.character(fields)
    labels <- as.character(unlist(names))
    if (length(cols) != length(labels)) {
      stop("'fields' and 'names' must have the same length", call. = FALSE)
    }
    warning("The 'names' argument is deprecated. Use a named vector: dgr_table(dat, c(FIELD = 'Label'))",
            call. = FALSE)
  }
  no_label <- is.na(labels) | labels == ""
  labels[no_label] <- cols[no_label]
  list(columns = cols, labels = labels)
}

detect_field_type <- function(x, cutoff = 7) {
  n_unique <- length(unique(x[!is.na(x)]))
  is_numeric <- is.numeric(x)
  list(
    is_continuous = n_unique > cutoff && is_numeric,
    n_unique = n_unique
  )
}

# Grouping key for `by`: a character vector plus the column order. Factors keep
# their level order (levels absent from the data are dropped); other types are
# sorted in their natural order. Missing values form a final "Missing" group.
by_groups <- function(v) {
  if (is.factor(v)) {
    lv <- levels(droplevels(v))
  } else {
    lv <- as.character(sort(unique(v[!is.na(v)])))
  }
  key <- as.character(v)
  if (anyNA(key)) {
    key[is.na(key)] <- "Missing"
    lv <- c(lv, "Missing")
  }
  list(key = key, levels = lv)
}

convert_navars <- function(x, navars) {
  if (is.numeric(x) && !is.numeric(navars)) {
    converted <- suppressWarnings(as.numeric(navars))
    if (any(is.na(converted))) {
      warning("Could not convert some 'navars' values to numeric")
      navars
    } else {
      converted
    }
  } else {
    navars
  }
}

summarize_continuous <- function(dat, field, label, cutoff, sig, by, navars, mtype) {
  x <- dat[[field]]
  navars_conv <- convert_navars(x, navars)
  x[x %in% navars_conv] <- NA
  
  type_info <- detect_field_type(x, cutoff)
  if (!type_info$is_continuous) {
    return(summarize_categorical(dat, field, label, cutoff, sig, by, navars, mtype))
  }
  
  centre <- function(v) {
    if (mtype != "geomean") return(mean(v, na.rm = TRUE))
    # The geometric mean is of the positive values only
    if (any(v > 0, na.rm = TRUE)) gm(v, na.rm = TRUE, neg.rm = TRUE) else NA
  }
  cell <- function(v) {
    v_obs <- v[!is.na(v)]
    if (length(v_obs) == 0) {
      return(format_cell(NA, NA, NA, NA, length(v), sig))
    }
    format_cell(stats::median(v_obs), centre(v_obs), min(v_obs), max(v_obs),
                sum(is.na(v)), sig)
  }

  if (!is.null(by)) {
    grp <- by_groups(dat[[by]])
    result <- lapply(grp$levels, function(g) cell(x[grp$key == g]))
    result <- c(result, list(cell(x)))
    names(result) <- c(grp$levels, "Total")

  } else {
    result <- list(Total = cell(x))
  }
  
  as_tibble_row(c(Variable = label, result), .name_repair = "unique")
}

summarize_categorical <- function(dat, field, label, cutoff, sig, by, navars, mtype) {
  x <- dat[[field]]
  navars_conv <- convert_navars(x, navars)
  x[x %in% navars_conv] <- NA
  x <- factor(x, exclude = NULL)
  
  lvls <- levels(x)
  counts <- table(x, useNA = "ifany")
  
  format_cat_value <- function(cnt, total) {
    pct <- if (total > 0) cnt / total * 100 else 0
    paste0(cnt, " (", signif(pct, sig), "%)")
  }
  
  if (!is.null(by)) {
    grp <- by_groups(dat[[by]])
    by_levels <- c(grp$levels, "Total")
    
    rows <- list()
    rows[[1]] <- c(Variable = label, stats::setNames(rep("", length(by_levels)), by_levels))
    
    for (j in seq_along(lvls)) {
      lvl <- lvls[j]
      lvl_val <- if (is.na(lvl)) "Missing" else paste0("- ", lvl)
      row_vals <- map_chr(by_levels, ~{
        if (.x == "Total") {
          grp_x <- x
        } else {
          grp_x <- x[grp$key == .x]
        }
        # Count by level position: the missing level cannot be looked up by name
        cnt <- sum(as.integer(grp_x) == j)
        format_cat_value(cnt, length(grp_x))
      })
      rows[[j + 1]] <- c(Variable = lvl_val, stats::setNames(row_vals, by_levels))
      names(rows)[j + 1] <- NULL
    }
    
    out <- tibble(Variable = map_chr(rows, 1))
    for (col in by_levels) {
      out[[col]] <- map_chr(rows, ~.x[[col]])
    }
    
  } else {
    total <- sum(counts)
    
    rows <- list()
    rows[[1]] <- c(Variable = label, Total = "")
    
    for (j in seq_along(lvls)) {
      lvl <- lvls[j]
      lvl_val <- if (is.na(lvl)) "Missing" else paste0("- ", lvl)
      rows[[j + 1]] <- c(Variable = lvl_val, Total = format_cat_value(counts[j], total))
    }
    
    out <- tibble(
      Variable = map_chr(rows, 1),
      Total = map_chr(rows, 2)
    )
  }
  
  out
}

format_cell <- function(md, gm, mn, mx, n_miss, sig) {
  paste0(
    signif(md, sig), " (", signif(gm, sig), ")\n",
    "[", signif(mn, sig), " ; ", signif(mx, sig), "]",
    if (isTRUE(n_miss > 0)) paste0(" {", n_miss, "}") else ""
  )
}

as_tibble_row <- function(x, .name_repair = "unique") {
  n_cols <- length(x)
  n_rows <- max(lengths(x))
  
  mat <- matrix(NA_character_, nrow = n_rows, ncol = n_cols)
  colnames(mat) <- names(x)
  
  for (i in seq_along(x)) {
    val <- x[[i]]
    if (length(val) == 1) {
      mat[, i] <- val
    } else {
      mat[seq_along(val), i] <- val
    }
  }
  
  tibble::as_tibble(mat, .name_repair = .name_repair)
}

#' Generate a summary table of descriptive data for every individual in a dataset suitable for tabulation in a report.
#'
#' @param dat An input data frame, with one row per unique individual.
#' @param fields A named character vector where names are column names and values are
#'   descriptive labels. An element without a name is used as both column name and label.
#'   For backward compatibility, can also be an unnamed character vector of column names,
#'   with their labels in `names`.
#' @param names Deprecated. Use a named vector for `fields` instead. Ignored, with a
#'   warning, if `fields` is named.
#' @param cutoff An integer defining the maximum number of unique values a variable should have to be considered categorical. Fields with more than this number of unique values are considered continuous for the purposes of the summary table (defaults to 7).
#' @param sig The number of significant digits summary values should have (defaults to 3).
#' @param by The field to use for grouping (a string). If not \code{NULL} (the default), the summary table will contain columns for each unique value of this field, as well as a column summarizing across all fields.
#' @param idvar Not used; kept so that existing calls work. `dat` must already have one row per individual.
#' @param navars A vector containing values that are to be interpreted as missing (defaults to "-99" and "-999"). `NA` values are always considered to be missing.
#' @param mtype The type of mean to apply; `geomean`, the geometric mean (default) or `mean`, the arithmetic mean. The geometric mean is of the positive values only.
#'
#' @return A data frame containing a summary of all the fields listed in \code{fields}, for each individual in the dataset (the dataset should not contain duplicated individuals), conditioned on the field in \code{by}. Continuous values are summarized as median, mean, range and number of missing values. Categorical values are summarized as count and relative percentage.
#'
#' @author Justin Wilkins, \email{justin.wilkins@@occams.com}
#'
#' @examples
#' dat <- data.frame(
#'   ID = 1:10,
#'   AGE = c(45, 52, 38, 61, 29, 55, 43, 67, 33, 48),
#'   SEX = c("M", "F", "M", "M", "F", "F", "M", "F", "M", "F")
#' )
#'
#' dgr_table(dat, c(AGE = "Age (years)", SEX = "Sex"))
#' dgr_table(dat, c(AGE = "Age (years)"), by = "SEX")
#'
#' @export
#' @importFrom dplyr group_by summarize bind_rows mutate select rename relocate
#' @importFrom purrr map map_chr pmap map_dfr map_depth
#' @importFrom stringr str_replace_all
#' @importFrom tibble as_tibble tibble
dgr_table <- function(dat, fields, names = NULL, cutoff = 7, sig = 3,
                      by = NULL, idvar = "ID", navars = c("-99", "-999"),
                      mtype = "geomean") {
  
  field_info <- parse_fields(fields, names)
  field_cols <- field_info$columns
  field_labels <- field_info$labels
  
  missing_cols <- setdiff(c(field_cols, by), base::names(dat))
  if (length(missing_cols) > 0) {
    stop("Column(s) not found in 'dat': ", paste(missing_cols, collapse = ", "))
  }
  
  n_row <- tibble(Variable = "N")
  if (!is.null(by)) {
    grp <- by_groups(dat[[by]])
    by_levels <- c(grp$levels, "Total")
    n_by <- as.vector(table(factor(grp$key, levels = grp$levels)))
    n_total <- nrow(dat)
    n_row <- tibble(Variable = "N", !!!stats::setNames(as.list(c(n_by, n_total)), by_levels))
  } else {
    n_row$Total <- as.character(nrow(dat))
  }
  
  n_row[] <- lapply(n_row, as.character)
  
  summaries <- pmap(list(field_cols, field_labels), ~{
    summarize_continuous(dat, ..1, ..2, cutoff, sig, by, navars, mtype)
  })
  
  summaries <- map(summaries, ~{
    .x[] <- lapply(.x, as.character)
    .x
  })
  
  out <- bind_rows(c(list(n_row), summaries))
  
  if (!is.null(by)) {
    col_names <- c("Variable", by_levels)
  } else {
    col_names <- c("Variable", "Total")
  }
  
  out <- out[, col_names, drop = FALSE]
  
  out
}
