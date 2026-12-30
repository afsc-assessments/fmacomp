# =============================================================================
# Package: fmacomp
# File: R/db_connect.R
# Author: Steve Barbeaux (NOAA Fisheries, Alaska Fisheries Science Center)
# License: CC0-1.0 (U.S. Government Public Domain)
#
# Disclaimer: This repository is a scientific product and is not official
# communication of the National Oceanic and Atmospheric Administration, or the
# United States Department of Commerce. All NOAA GitHub project code is provided
# on an "as is" basis and the user assumes responsibility for its use.
# =============================================================================

#' Get Active FMA Data Security Mode
#'
#' Reads the `FMA_DATA_MODE` environment variable (`"synthetic"` by default, or
#' `"confidential"` when enabled explicitly in a local interactive R session).
#'
#' @return Character scalar: `"synthetic"` or `"confidential"`.
#' @export
#' @examples
#' fma_get_mode()
fma_get_mode <- function() {
  mode <- tolower(trimws(Sys.getenv("FMA_DATA_MODE", unset = "synthetic")))
  if (!mode %in% c("synthetic", "confidential")) {
    stop("Invalid FMA_DATA_MODE: '", mode, "'. Expected 'synthetic' or 'confidential'.", call. = FALSE)
  }
  mode
}

#' Assert Confidential Data Mode Is Enabled
#'
#' Internal guard ensuring live Oracle queries cannot execute accidentally while
#' `FMA_DATA_MODE = "synthetic"`.
#'
#' @return Invisibly returns `TRUE` when `FMA_DATA_MODE == "confidential"`;
#'   otherwise throws an informative error.
#' @keywords internal
fma_require_confidential_mode <- function() {
  if (fma_get_mode() != "confidential") {
    stop(
      "Live database access is disabled while FMA_DATA_MODE='synthetic'. ",
      "In your local interactive R session, run:\n",
      "  Sys.setenv(FMA_DATA_MODE = 'confidential')",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Connect to an Oracle / ODBC Database Using OS Keyring Credentials
#'
#' Authenticates to an Oracle ODBC Data Source Name (`dsn`) by retrieving
#' credentials directly from the operating system credential store via
#' `keyring::key_get()`. Passwords are passed inline to [DBI::dbConnect()] so
#' plaintext password variables never persist in `.GlobalEnv` or `.RData`.
#'
#' @param service Character scalar naming the `keyring` service entry (e.g.,
#'   `"afsc"` or `"akfin"`).
#' @param dsn Character scalar naming the ODBC Data Source Name configured in
#'   ODBC Data Source Administrator. Defaults to `service`.
#' @param username Optional explicit database username. When `NULL`, looked up
#'   from `keyring::key_list(service)$username[key_index]`.
#' @param key_index Integer index into `keyring::key_list(service)$username`
#'   when multiple accounts are stored under `service` (default `1L`).
#' @param bigint Character scalar passed to `odbc::odbc()` controlling 64-bit
#'   integer conversion (default `"numeric"` for fast `data.table` arithmetic).
#' @param ... Additional driver/connection arguments forwarded to
#'   [DBI::dbConnect()] (for example, `FetchBufferSize = 10485760` on Oracle
#'   Instant Client ODBC DSNs to increase row prefetch batch size over VPN).
#'
#' @return An active `DBIConnection` object. Disconnect with `DBI::dbDisconnect()`
#'   when finished.
#' @export
#' @examples
#' \dontrun{
#' Sys.setenv(FMA_DATA_MODE = "confidential")
#' afsc  <- fma_connect_afsc()
#' akfin <- fma_connect_akfin()
#' DBI::dbDisconnect(afsc)
#' DBI::dbDisconnect(akfin)
#' }
fma_connect_oracle <- function(service = "afsc", dsn = service, username = NULL,
                               key_index = 1L, bigint = "numeric", ...) {
  fma_require_confidential_mode()

  if (!requireNamespace("keyring", quietly = TRUE)) {
    stop("Package 'keyring' is required: install.packages('keyring')", call. = FALSE)
  }
  if (!requireNamespace("DBI", quietly = TRUE) || !requireNamespace("odbc", quietly = TRUE)) {
    stop("Packages 'DBI' and 'odbc' are required: install.packages(c('DBI', 'odbc'))", call. = FALSE)
  }

  if (is.null(username)) {
    keys <- keyring::key_list(service = service)
    if (nrow(keys) < key_index) {
      stop(
        "Keyring service '", service, "' has ", nrow(keys),
        " entry/entries, so key_index = ", key_index, " was not found.",
        call. = FALSE
      )
    }
    username <- keys$username[[key_index]]
  }

  DBI::dbConnect(
    odbc::odbc(),
    dsn,
    UID    = username,
    PWD    = keyring::key_get(service = service, username = username),
    bigint = bigint,
    ...
  )
}

#' @rdname fma_connect_oracle
#' @export
fma_connect_afsc <- function(key_index = 1L, username = NULL, bigint = "numeric", ...) {
  fma_connect_oracle(service = "afsc", dsn = "afsc", username = username,
                     key_index = key_index, bigint = bigint, ...)
}

#' @rdname fma_connect_oracle
#' @export
fma_connect_akfin <- function(key_index = 1L, username = NULL, bigint = "numeric", ...) {
  fma_connect_oracle(service = "akfin", dsn = "akfin", username = username,
                     key_index = key_index, bigint = bigint, ...)
}

#' Resolve a Relative File Path Inside `data/synthetic/` or `data/confidential/`
#'
#' @param filename Relative file name (e.g., `"mock_summary.rds"`). Path
#'   traversal (`..`) and absolute paths are rejected.
#' @param mode Data mode (`"synthetic"` or `"confidential"`), defaulting to
#'   [fma_get_mode()].
#'
#' @return Character scalar giving the relative path under `data/synthetic/` or
#'   `data/confidential/`.
#' @export
#' @examples
#' fma_data_path("mock_summary.rds", mode = "synthetic")
fma_data_path <- function(filename, mode = fma_get_mode()) {
  if (grepl("\\.\\.", filename) || grepl("^[/\\\\]", filename)) {
    stop("filename must be a relative path inside the data directory.", call. = FALSE)
  }
  base_dir <- if (identical(mode, "confidential")) {
    file.path("data", "confidential")
  } else {
    file.path("data", "synthetic")
  }
  file.path(base_dir, filename)
}

#' Load a Local Data Extract According to `FMA_DATA_MODE`
#'
#' Reads `.rds`, `.csv`, or `.parquet` extracts from `data/synthetic/` (default)
#' or `data/confidential/` (when `mode = "confidential"`).
#'
#' @inheritParams fma_data_path
#'
#' @return A `data.frame` (or R object stored in `.rds`).
#' @export
fma_load_extract <- function(filename, mode = fma_get_mode()) {
  path <- fma_data_path(filename, mode = mode)
  if (!file.exists(path)) {
    stop("Data file not found at '", path, "' (mode = '", mode, "').", call. = FALSE)
  }
  ext <- tolower(tools::file_ext(path))
  switch(
    ext,
    "rds" = readRDS(path),
    "csv" = utils::read.csv(path, stringsAsFactors = FALSE),
    "parquet" = {
      if (!requireNamespace("arrow", quietly = TRUE)) {
        stop("Install 'arrow' to read .parquet files: install.packages('arrow')", call. = FALSE)
      }
      arrow::read_parquet(path)
    },
    stop("Unsupported extract extension '.", ext, "'. Use .rds, .parquet, or .csv.", call. = FALSE)
  )
}
