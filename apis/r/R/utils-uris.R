is_remote_uri <- function(x) {
  string_starts_with(x, "s3://") | string_starts_with(x, "tiledb://")
}

# Drop-in replacement for file.paths() that ignores the platform separator when
# constructing remote S3 or TileDB URIs
file_path <- function(..., fsep = .Platform$file.sep) {
  paths <- list(...)
  if (is_remote_uri(paths[[1]])) {
    fsep <- "/"
  }
  file.path(..., fsep = fsep)
}

#' Return the scheme of a URI
#' @noRd
uri_scheme <- function(uri) {
  stopifnot(is_scalar_character(uri))
  uri_parts <- strsplit(uri, "://")[[1]]
  if (length(uri_parts) == 1) {
    return(NULL)
  }
  uri_parts[[1]]
}

#' Remove the scheme from a URI
#'
#' Only the leading scheme is removed, so the storage URI embedded in a TileDB
#' Cloud creation URI (e.g. `tiledb://namespace/s3://bucket/name`) is kept.
#'
#' @noRd
uri_scheme_remove <- function(uri) {
  stopifnot(is_scalar_character(uri))
  sub("^.*?://", "", uri, perl = TRUE)
}

#' Return a URI relative to a parent URI
#' This takes URI schemes into account and errors if they do not match. URIs
#' without a scheme are treated as `file://` URIs.
#'
#' @noRd
#'
make_uri_relative <- function(uri, relative_to) {
  stopifnot(
    "'uri' and 'relative_to' must be scalar character vectors" = is_scalar_character(
      uri
    ) &&
      is_scalar_character(relative_to)
  )

  uri_scheme <- uri_scheme(uri)
  relative_to_scheme <- uri_scheme(relative_to)
  if (uri_scheme %||% "file" != relative_to_scheme %||% "file") {
    stop(
      "Unable to make relative path between URIs with different schemes",
      call. = FALSE
    )
  }

  # Remove schemes from URIs before calculating relative path
  uri <- uri_scheme_remove(uri)
  relative_to <- uri_scheme_remove(relative_to)

  if (!fs::path_has_parent(uri, relative_to)) {
    stop(
      "Unable to make relative path between URIs with no common parent",
      call. = FALSE
    )
  }

  fs::path_rel(
    path = uri_scheme_remove(uri),
    start = uri_scheme_remove(relative_to)
  )
}

#' Check whether a URI is located beneath a parent URI
#'
#' URIs without a scheme are treated as `file://` URIs.
#'
#' @param uri,parent Scalar character URIs.
#'
#' @return `TRUE` if `uri` shares a scheme with `parent` and is located beneath
#' it, otherwise `FALSE`.
#'
#' @noRd
#'
uri_has_parent <- function(uri, parent) {
  stopifnot(is_scalar_character(uri), is_scalar_character(parent))
  identical(uri_scheme(uri) %||% "file", uri_scheme(parent) %||% "file") &&
    fs::path_has_parent(uri_scheme_remove(uri), uri_scheme_remove(parent))
}

#' Determine the URI used to store a collection member
#'
#' Implements the URI logic for `SOMACollectionBase$set()`, matching
#' `SOMAGroup.set()` in the Python API.
#'
#' @param uri URI of the member object.
#' @param parent_uri URI of the parent collection.
#' @param relative `NULL`, `TRUE`, or `FALSE`. If `NULL`, the member is stored
#' relative to `parent_uri` when it is located beneath it, and absolute
#' otherwise; `tiledb://` URIs are always stored as absolute. If `TRUE`, an
#' error is raised when `uri` is not located beneath `parent_uri`.
#'
#' @return A list with `uri`, the URI to store, and `relative`, a logical
#' indicating whether `uri` is relative to `parent_uri`.
#'
#' @noRd
#'
member_uri <- function(uri, parent_uri, relative = NULL) {
  stopifnot(
    is_scalar_character(uri),
    is_scalar_character(parent_uri),
    "'relative' must be TRUE, FALSE, or NULL" = is.null(relative) ||
      isTRUE(relative) ||
      isFALSE(relative)
  )

  # TileDB Cloud (v2) does not use relative URIs
  if (is.null(relative) && identical(uri_scheme(uri), "tiledb")) {
    relative <- FALSE
  }

  # An explicit `relative = TRUE` lets make_uri_relative() raise the error
  # when a relative URI is not possible
  if (isTRUE(relative) || (is.null(relative) && uri_has_parent(uri, parent_uri))) {
    return(list(
      uri = as.character(make_uri_relative(uri, parent_uri)),
      relative = TRUE
    ))
  }

  list(uri = uri, relative = FALSE)
}

#' Detects whether a provided URI is a child relative URI to the parent.
#' @noRd
is_relative_uri <- function(uri) {
  stopifnot(is_scalar_character(uri))
  return(
    !grepl("://", uri, fixed = TRUE) &&
      !startsWith(uri, "/") &&
      !startsWith(uri, "~")
  )
}
