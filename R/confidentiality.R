# =============================================================================
# Package: fmacomp
# File: R/confidentiality.R
# Author: Steve Barbeaux (NOAA Fisheries, Alaska Fisheries Science Center)
# License: CC0-1.0 (U.S. Government Public Domain)
#
# Disclaimer: This repository is a scientific product and is not official
# communication of the National Oceanic and Atmospheric Administration, or the
# United States Department of Commerce. All NOAA GitHub project code is provided
# on an "as is" basis and the user assumes responsibility for its use.
# =============================================================================

#' Screen Aggregated Fisheries Summaries Using the MSA Rule of Three
#'
#' Aggregates fishery records by `group_cols` and suppresses strata with fewer
#' than `min_vessels` distinct vessels/permits (and optionally fewer than
#' `min_processors` distinct processors) to protect Magnuson-Stevens Act (MSA)
#' confidential observer and landings records prior to public display or export.
#'
#' @param df A `data.frame` or `data.table` of fishery records.
#' @param group_cols Character vector of grouping column names (e.g.,
#'   `c("NMFS_AREA", "GEAR_TYPE")`).
#' @param value_cols Character vector of numeric metric columns to sum and
#'   screen (masked to `NA_real_` when confidential).
#' @param vessel_col Character scalar naming the unique vessel or permit column
#'   (default `"VESSEL_ID"`).
#' @param processor_col Optional character scalar naming the unique processor
#'   column, or `NULL` if processor screening does not apply.
#' @param min_vessels Integer minimum distinct vessels required per stratum
#'   (default `3L`).
#' @param min_processors Integer minimum distinct processors required when
#'   `processor_col` is supplied (default `3L`).
#' @param drop_confidential Logical; if `TRUE`, drops confidential rows entirely;
#'   if `FALSE` (default), retains rows with `IS_CONFIDENTIAL = TRUE` and `NA`
#'   metrics.
#'
#' @return A `data.frame` containing `group_cols`, `IS_CONFIDENTIAL`,
#'   `VESSEL_COUNT_PUBLIC` (`NA` when confidential), and screened `value_cols`.
#' @export
#' @examples
#' synth <- data.frame(
#'   NMFS_AREA = c(rep(610, 6), rep(630, 4)),
#'   GEAR_TYPE = c(rep("TRW", 6), rep("HAL", 4)),
#'   VESSEL_ID = c("V1", "V2", "V3", "V1", "V2", "V3", "V8", "V9", "V8", "V9"),
#'   CATCH_MT  = c(10, 12, 15, 8, 9, 11, 4, 5, 3, 6)
#' )
#' fma_screen_summary(synth, group_cols = c("NMFS_AREA", "GEAR_TYPE"), value_cols = "CATCH_MT")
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
  if (length(missing_cols) > 0L) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  split_key <- interaction(df[group_cols], drop = TRUE, sep = "||")
  pieces <- split(df, split_key)

  out_list <- lapply(pieces, function(sub) {
    row_out <- sub[1L, group_cols, drop = FALSE]
    n_vess <- length(unique(stats::na.omit(sub[[vessel_col]])))
    pass_vess <- n_vess >= min_vessels

    pass_proc <- TRUE
    if (!is.null(processor_col)) {
      n_proc <- length(unique(stats::na.omit(sub[[processor_col]])))
      pass_proc <- n_proc >= min_processors
    }

    is_non_conf <- pass_vess && pass_proc
    row_out$IS_CONFIDENTIAL <- !is_non_conf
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
