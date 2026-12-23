# =============================================================================
# Interactive One-Time Credential Setup (R)
# =============================================================================
# IMPORTANT: Run this script YOURSELF in RStudio, Positron, or an external R
# terminal — NEVER run it through the AI chat or paste passwords into chat.
#
# Required package: install.packages("keyring")
# =============================================================================

setup_fma_credential <- function(service = "fma_oracle_afsc") {
  if (!requireNamespace("keyring", quietly = TRUE)) {
    stop("Package 'keyring' is required. Install it with: install.packages('keyring')", call. = FALSE)
  }
  if (!interactive()) {
    stop("Run setup_fma_credential() only in an interactive R session.", call. = FALSE)
  }

  cat(sprintf("\n--- Configuring Windows Credential Manager entry: '%s' ---\n", service))
  username <- trimws(readline(prompt = "Database Username (e.g., NORPAC/AFSC user): "))
  if (!nzchar(username)) {
    stop("Username cannot be empty.", call. = FALSE)
  }

  # keyring::key_set prompts securely via OS / IDE password dialog without echoing
  keyring::key_set(service = service, username = username)
  cat(sprintf(
    "[OK] Stored credentials for user '%s' under Windows Credential Manager service '%s'.\n",
    username, service
  ))
  invisible(TRUE)
}

if (interactive()) {
  message("Run `setup_fma_credential('fma_oracle_afsc')` or `setup_fma_credential('fma_oracle_akfin')` to store your DB password securely.")
}
