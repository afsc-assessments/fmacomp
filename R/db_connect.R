# =============================================================================
# R/db_connect.R — Secure FMA Database & Extract Access
# =============================================================================
# Routes automatically between:
#   - FMA_DATA_MODE = "synthetic"    -> safe mock data in data/synthetic/ (default)
#   - FMA_DATA_MODE = "confidential" -> live Oracle/ODBC or data/confidential/
# =============================================================================

fma_get_mode <- function() {
  mode <- tolower(trimws(Sys.getenv("FMA_DATA_MODE", unset = "synthetic")))
  if (!mode %in% c("synthetic", "confidential")) {
    stop("Invalid FMA_DATA_MODE: '", mode, "'. Expected 'synthetic' or 'confidential'.", call. = FALSE)
  }
  mode
}

fma_require_confidential_mode <- function() {
  if (fma_get_mode() != "confidential") {
    stop(
      "Live database access is disabled while FMA_DATA_MODE='synthetic'. ",
      "In your local interactive R session (outside AI tools), run:\n",
      "  Sys.setenv(FMA_DATA_MODE = 'confidential')",
      call. = FALSE
    )
  }
}

#' Connect to Oracle / ODBC using credentials stored in Windows Credential Manager
#'
#' Passwords are passed inline to DBI::dbConnect() and NEVER assigned to variables
#' in .GlobalEnv (preventing exposure in the RStudio/Positron Environment pane or .RData).
#'
#' @param service Keyring service name (e.g. "afsc" or "akfin")
#' @param dsn ODBC Data Source Name configured in Windows ODBC Administrator (defaults to `service`)
#' @param username Optional explicit DB username; if NULL, looked up via `keyring::key_list(service)$username[key_index]`
#' @param key_index Index into `keyring::key_list(service)$username` when multiple accounts exist (e.g. 2L for "afsc", 1L for "akfin")
#' @return A DBI connection object (call DBI::dbDisconnect(con) when finished)
fma_connect_oracle <- function(service = "afsc", dsn = service, username = NULL, key_index = 1L) {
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
    UID = username,
    PWD = keyring::key_get(service = service, username = username)
  )
}

#' Convenience wrappers matching existing local 'afsc' (entry 2) and 'akfin' (entry 1) keyrings
fma_connect_afsc <- function(key_index = 2L, username = NULL) {
  fma_connect_oracle(service = "afsc", dsn = "afsc", username = username, key_index = key_index)
}

fma_connect_akfin <- function(key_index = 1L, username = NULL) {
  fma_connect_oracle(service = "akfin", dsn = "akfin", username = username, key_index = key_index)
}

#' Resolve a file path in either data/synthetic/ or data/confidential/
#'
#' @param filename Relative file name (e.g. "mock_summary.rds" or "synthetic_mock_summary.rds")
#' @param mode Defaults to fma_get_mode()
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

#' Load a local dataset extract (.rds, .parquet, .csv) according to FMA_DATA_MODE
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
