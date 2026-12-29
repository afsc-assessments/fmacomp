# =============================================================================
# Package: fmacomp
# File: R/sql_utils.R
# Author: Steve Barbeaux (NOAA Fisheries, Alaska Fisheries Science Center)
# License: CC0-1.0 (U.S. Government Public Domain)
#
# Disclaimer: This repository is a scientific product and is not official
# communication of the National Oceanic and Atmospheric Administration, or the
# United States Department of Commerce. All NOAA GitHub project code is provided
# on an "as is" basis and the user assumes responsibility for its use.
# =============================================================================

#' Resolve and Read a Bundled SQL Template File
#'
#' Locates a `.sql` template shipped in `inst/sql/` of the `fmacomp` package
#' (via [base::system.file()]) or inside a local `sql_dir` override, and returns
#' its lines as a character vector.
#'
#' @param filename Character scalar naming the SQL file (e.g., `"dom_length.sql"`).
#' @param sql_dir Optional directory path containing custom SQL files. Defaults
#'   to `NULL`, which resolves from the installed `fmacomp` package (`inst/sql/`).
#'
#' @return A character vector of SQL lines suitable for [sql_filter()],
#'   [sql_add()], and [sql_run()].
#' @export
#' @examples
#' sql_lines <- sql_read("dom_catch.sql")
#' head(sql_lines, 5)
sql_read <- function(filename, sql_dir = NULL) {
  path <- resolve_sql_path(filename, sql_dir = sql_dir)
  readLines(path, warn = FALSE)
}

#' Format a Vector as a Quoted SQL Filter List
#'
#' Collapses a vector of values into single-quoted comma-separated SQL literals
#' (e.g., `c(202, 203)` becomes `"'202','203'"`).
#'
#' @param x Vector of values to quote and collapse.
#'
#' @return A length-1 character string of single-quoted SQL literals.
#' @export
#' @examples
#' collapse_filters(c("PCOD", "POLL"))
collapse_filters <- function(x) {
  sprintf("'%s'", paste(x, collapse = "','"))
}

#' Inject a Raw SQL Snippet at a Comment Flag
#'
#' Replaces lines matching `flag` in a character vector of SQL code with `x`.
#'
#' @param x Character string to substitute into the SQL template.
#' @param sql_code Character vector of SQL lines (e.g., from [sql_read()]).
#' @param flag Comment marker in `sql_code` identifying the insertion line.
#'
#' @return Modified character vector of SQL lines.
#' @export
#' @examples
#' q <- c("SELECT * FROM tbl WHERE area", "-- insert region")
#' sql_add("BETWEEN 500 AND 539", q, flag = "-- insert region")
sql_add <- function(x, sql_code, flag = "-- insert table") {
  i <- suppressWarnings(grep(flag, sql_code))
  sql_code[i] <- x
  sql_code
}

#' Inject a Parameterized SQL Comparison or `IN (...)` Clause at a Comment Flag
#'
#' Replaces lines matching `flag` in `sql_code` with `<sql_precode> ('v1','v2',...)`.
#'
#' @param sql_precode SQL comparison operator (`"="`, `"IN"`, `"<="`, `">="`).
#' @param x Vector of filter values passed to [collapse_filters()].
#' @param sql_code Character vector of SQL lines.
#' @param flag Comment marker in `sql_code` identifying the insertion line.
#'
#' @return Modified character vector of SQL lines.
#' @export
#' @examples
#' q <- c("SELECT * FROM tbl WHERE species", "-- insert species")
#' sql_filter("IN", 202, q, flag = "-- insert species")
sql_filter <- function(sql_precode = "=", x, sql_code, flag = "-- insert species") {
  i <- suppressWarnings(grep(flag, sql_code))
  sql_code[i] <- paste0(sql_precode, " (", collapse_filters(x), ")")
  sql_code
}

#' Execute a Parameterized SQL Query Over a DBI Connection
#'
#' Collapses a multi-line character vector into a single SQL statement and
#' executes it via [DBI::dbGetQuery()].
#'
#' @param database An active `DBIConnection` object (e.g., from [fma_connect_afsc()]).
#' @param query Character vector of SQL lines.
#'
#' @return A `data.frame` containing the query result set.
#' @export
sql_run <- function(database, query) {
  query_str <- paste(query, collapse = "\n")
  DBI::dbGetQuery(database, query_str)
}

#' Format Numeric Values with Thousands Separators
#'
#' Rounds numeric inputs to integers and formats them with comma separators.
#'
#' @param number Numeric vector to format.
#'
#' @return A character vector of comma-formatted integers.
#' @export
#' @examples
#' comma(c(1440, 250000))
comma <- function(number) {
  format(round(as.numeric(number), digits = 0), big.mark = ",")
}
