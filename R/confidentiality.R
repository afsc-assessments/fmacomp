# =============================================================================
# R/confidentiality.R — NOAA / MSA Observer Confidentiality Screening ("Rule of 3")
# =============================================================================
# Screens grouped summaries to prevent disclosure of confidential fisheries data
# where fewer than `min_vessels` distinct vessels (or permits) or fewer than
# `min_processors` distinct processors contribute to a summary stratum.
# =============================================================================

#' Apply Rule-of-Three confidentiality suppression to an aggregated data frame
#'
#' @param df Data frame containing raw or pre-grouped records
#' @param group_cols Character vector of grouping column names (e.g. c("NMFS_AREA", "GEAR_TYPE"))
#' @param value_cols Character vector of numeric metric columns to sum and screen
#' @param vessel_col Column identifying unique vessel or permit (required)
#' @param processor_col Optional column identifying unique processor/buyer
#' @param min_vessels Minimum distinct vessels required per stratum (default 3L)
#' @param min_processors Minimum distinct processors required when processor_col is supplied (default 3L)
#' @param drop_confidential If TRUE, drops confidential strata; if FALSE (default), masks values with NA
fma_screen_summary <- function(
  df,
  group_cols,
  value_cols,
  vessel_col = "VESSEL_ID",
  processor_col = NULL,
  min_vessels = 3L,
  min_processors = 3L,
  drop_confidential = FALSE
) {
  req_cols <- unique(c(group_cols, value_cols, vessel_col, processor_col))
  missing_cols <- setdiff(req_cols, names(df))
  if (length(missing_cols) > 0) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  split_key <- interaction(df[group_cols], drop = TRUE, sep = "||")
  pieces <- split(df, split_key)

  out_list <- lapply(pieces, function(sub) {
    row_out <- sub[1, group_cols, drop = FALSE]
    n_vess <- length(unique(stats::na.omit(sub[[vessel_col]])))
    pass_vess <- n_vess >= min_vessels

    pass_proc <- TRUE
    if (!is.null(processor_col)) {
      n_proc <- length(unique(stats::na.omit(sub[[processor_col]])))
      pass_proc <- n_proc >= min_processors
    }

    is_non_conf <- pass_vess && pass_proc
    row_out$IS_CONFIDENTIAL <- !is_non_conf
    # Do NOT expose exact vessel/processor counts < threshold in public tables
    row_out$VESSEL_COUNT_PUBLIC <- if (is_non_conf) n_vess else NA_integer_

    for (col in value_cols) {
      row_out[[col]] <- if (is_non_conf) sum(sub[[col]], na.rm = TRUE) else NA_real_
    }
    row_out
  })

  res <- do.call(rbind, out_list)
  rownames(res) <- NULL
  if (isTRUE(drop_confidential)) {
    res <- res[!res$IS_CONFIDENTIAL, , drop = FALSE]
  }
  res
}
