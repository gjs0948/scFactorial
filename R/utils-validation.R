# Internal validation helpers used by the analysis modules.

.scf_stop <- function(..., call. = FALSE) {
  stop(..., call. = call.)
}

.scf_assert_scalar <- function(x, name, type = c("character", "numeric", "logical")) {
  type <- match.arg(type)
  type_check <- switch(
    type,
    character = is.character(x),
    numeric = is.numeric(x),
    logical = is.logical(x)
  )
  valid <- length(x) == 1L && !is.na(x) && type_check
  if (!valid) {
    .scf_stop("`", name, "` must be one non-missing ", type, " value.")
  }
  invisible(x)
}

.scf_assert_columns <- function(data, columns, data_name = "data") {
  missing_columns <- setdiff(columns, colnames(data))
  if (length(missing_columns) > 0L) {
    .scf_stop(
      "`", data_name, "` is missing required column(s): ",
      paste(missing_columns, collapse = ", "), "."
    )
  }
  invisible(data)
}

.scf_assert_named_list <- function(x, name) {
  if (!is.list(x) || is.null(names(x)) || anyNA(names(x)) || any(!nzchar(names(x)))) {
    .scf_stop("`", name, "` must be a named list.")
  }
  invisible(x)
}

.scf_require_namespace <- function(package) {
  if (!requireNamespace(package, quietly = TRUE)) {
    .scf_stop("Package `", package, "` is required for this operation.")
  }
  invisible(TRUE)
}

.scf_bind_rows <- function(x) {
  if (length(x) == 0L) {
    return(data.frame())
  }
  dplyr::bind_rows(x)
}

.scf_empty_failures <- function() {
  data.frame(
    celltype = character(),
    stage = character(),
    error = character(),
    stringsAsFactors = FALSE
  )
}
