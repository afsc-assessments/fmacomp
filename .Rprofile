# Workspace .Rprofile — Confidentiality & Credential Hygiene for R Sessions
local({
  # 1. Prevent accidental dumping of in-memory observer data or console history
  Sys.setenv(R_HISTSIZE = "0")
  if (file.exists(".RData")) {
    warning(
      "SECURITY WARNING: Found '.RData' in project root! ",
      "Delete it immediately so confidential FMA data is not persisted on disk.",
      call. = FALSE
    )
  }

  # 2. Default to synthetic data mode unless explicitly overridden by the user
  if (!nzchar(Sys.getenv("FMA_DATA_MODE"))) {
    Sys.setenv(FMA_DATA_MODE = "synthetic")
  }

  # 3. Remind interactive users never to save workspace image on exit
  if (interactive()) {
    message(
      "[FMA Lockdown] Active FMA_DATA_MODE = '", Sys.getenv("FMA_DATA_MODE"),
      "'. Run R with --no-save (or disable 'Save workspace to .RData on exit' in RStudio/Positron)."
    )
  }
})
