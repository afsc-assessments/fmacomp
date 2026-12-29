# =============================================================================
# Package: fmacomp
# File: R/FMA_ISS.R
# Author: Steve Barbeaux (NOAA Fisheries, Alaska Fisheries Science Center)
# License: CC0-1.0 (U.S. Government Public Domain)
#
# Disclaimer: This repository is a scientific product and is not official
# communication of the National Oceanic and Atmospheric Administration, or the
# United States Department of Commerce. All NOAA GitHub project code is provided
# on an "as is" basis and the user assumes responsibility for its use.
# =============================================================================

#' Rolling Nearest-Date Match Between Port Deliveries and Fish Tickets
#'
#' Matches each unique `(DELIVERING_VESSEL, DELIVERY_DATE)` pair in port observer
#' length data to the closest fish ticket record within `ndays` using an
#' \eqn{O(N \log M)} `data.table` rolling join (`roll = "nearest"`).
#'
#' @param length_data A `data.frame` or `data.table` of port length records
#'   containing `DELIVERING_VESSEL` and `DELIVERY_DATE`.
#' @param fish_ticket A `data.frame` or `data.table` of collapsed fish ticket
#'   records containing `DELIVERING_VESSEL`, `DELIVERY_DATE`, and `TONS_LANDED`.
#' @param ndays Integer maximum absolute date difference in days allowed for a
#'   fuzzy match (default `7L`).
#'
#' @return A `data.table` with all rows of `length_data` (preserving original row
#'   order) and matched fish ticket columns (`TONS_LANDED`, `date_diff`).
#' @export
#' @examples
#' ld <- data.frame(DELIVERING_VESSEL = c(501, 501), DELIVERY_DATE = c("2009-03-10", "2009-06-01"))
#' ft <- data.frame(DELIVERING_VESSEL = 501, DELIVERY_DATE = "2009-03-08", TONS_LANDED = 25.5)
#' fuzzy_dates_dt(ld, ft, ndays = 7L)
fuzzy_dates_dt <- function(length_data, fish_ticket, ndays = 7L) {
  ld <- data.table::as.data.table(data.table::copy(length_data))
  ft <- data.table::as.data.table(data.table::copy(fish_ticket))

  ld[, .LD_ROW_ID := .I]
  ld[, .LD_DATE := as.Date(DELIVERY_DATE)]
  ft[, .FT_ID := .I]
  ft[, .FT_DATE := as.Date(DELIVERY_DATE)]

  ft_valid <- ft[!is.na(DELIVERING_VESSEL) & !is.na(.FT_DATE)]
  data.table::setkey(ft_valid, DELIVERING_VESSEL, .FT_DATE)

  ld_keys <- unique(ld[!is.na(DELIVERING_VESSEL) & !is.na(.LD_DATE), .(DELIVERING_VESSEL, .LD_DATE)])

  if (nrow(ld_keys) == 0L || nrow(ft_valid) == 0L) {
    ld[, c(".LD_ROW_ID", ".LD_DATE") := NULL]
    ld[, TONS_LANDED := NA_real_]
    return(ld)
  }

  matched <- ft_valid[, .(DELIVERING_VESSEL, .FT_DATE, .FT_ID, .FT_ACTUAL_DATE = .FT_DATE)][
    ld_keys,
    on = .(DELIVERING_VESSEL, .FT_DATE = .LD_DATE),
    roll = "nearest"
  ]
  matched[, date_diff := abs(as.numeric(.FT_DATE - .FT_ACTUAL_DATE))]
  matched <- matched[!is.na(.FT_ID) & date_diff <= ndays]

  ft_cols_drop <- intersect(c("DELIVERING_VESSEL", "DELIVERY_DATE", ".FT_DATE", "FISH_TICKET_NO"), names(ft))
  ft_payload <- ft[, setdiff(names(ft), ft_cols_drop), with = FALSE]
  matched_full <- merge(
    matched[, .(DELIVERING_VESSEL, .LD_DATE = .FT_DATE, .FT_ID, date_diff)],
    ft_payload,
    by = ".FT_ID",
    all.x = TRUE
  )
  matched_full[, .FT_ID := NULL]

  out <- merge(ld, matched_full, by = c("DELIVERING_VESSEL", ".LD_DATE"), all.x = TRUE, sort = FALSE)
  data.table::setorder(out, .LD_ROW_ID)
  out[, c(".LD_ROW_ID", ".LD_DATE") := NULL]
  out
}

#' Build Haul-Deduplicated Average Fish Weight Lookup Tables
#'
#' Deduplicates at-sea observer records to unique hauls (`(SOURCE, HAUL_JOIN)`)
#' and computes ratio-of-sums mean fish weights (`kg / fish`) across a 7-tier
#' nested stratification hierarchy (`YAGM`, `YGM`, `YGQ`, `YAM`, `YAQ`, `YG`, `Y`).
#'
#' @param haul_dt A `data.table` or `data.frame` of at-sea observer records
#'   containing `SOURCE`, `HAUL_JOIN`, `YEAR`, `AREA2`, `GEAR`, `QUARTER`,
#'   `MONTH`, `EXTRAPOLATED_WEIGHT` (kg), and `NUMB` (extrapolated fish count).
#'
#' @return A named list of 7 `data.table` lookup tables (`YAGM`, `YGM`, `YGQ`,
#'   `YAM`, `YAQ`, `YG`, `Y`), each with column `AVE_WT` (`kg / fish`).
#' @export
build_avewt_hierarchy <- function(haul_dt) {
  haul_dt <- data.table::as.data.table(haul_dt)
  u_hauls <- unique(
    haul_dt[EXTRAPOLATED_WEIGHT > 0 & NUMB > 0,
            .(SOURCE, HAUL_JOIN, YEAR, AREA2, GEAR, QUARTER, MONTH, EXTRAPOLATED_WEIGHT, NUMB)],
    by = c("SOURCE", "HAUL_JOIN")
  )
  list(
    YAGM = u_hauls[, .(AVE_WT = sum(EXTRAPOLATED_WEIGHT) / sum(NUMB)), by = .(YEAR, AREA2, GEAR, MONTH)],
    YGM  = u_hauls[, .(AVE_WT = sum(EXTRAPOLATED_WEIGHT) / sum(NUMB)), by = .(YEAR, GEAR, MONTH)],
    YGQ  = u_hauls[, .(AVE_WT = sum(EXTRAPOLATED_WEIGHT) / sum(NUMB)), by = .(YEAR, GEAR, QUARTER)],
    YAM  = u_hauls[, .(AVE_WT = sum(EXTRAPOLATED_WEIGHT) / sum(NUMB)), by = .(YEAR, AREA2, MONTH)],
    YAQ  = u_hauls[, .(AVE_WT = sum(EXTRAPOLATED_WEIGHT) / sum(NUMB)), by = .(YEAR, AREA2, QUARTER)],
    YG   = u_hauls[, .(AVE_WT = sum(EXTRAPOLATED_WEIGHT) / sum(NUMB)), by = .(YEAR, GEAR)],
    Y    = u_hauls[, .(AVE_WT = sum(EXTRAPOLATED_WEIGHT) / sum(NUMB)), by = .(YEAR)]
  )
}

#' Impute Stratum Average Fish Weight In-Place
#'
#' Populates column `AVEWT` (`kg / fish`) on `dt` using a consistent gear-first
#' fallback hierarchy: `YAGM -> YGM -> YGQ -> YAM -> YAQ -> YG -> Y`.
#'
#' @param dt A `data.table` containing `YEAR`, `AREA2`, `GEAR`, `QUARTER`, and `MONTH`.
#' @param avwt Named list of lookup tables returned by [build_avewt_hierarchy()].
#'
#' @return Modified `data.table` `dt` with column `AVEWT` added in-place.
#' @export
assign_avewt_inplace <- function(dt, avwt) {
  dt[, c(".wt_yagm", ".wt_ygm", ".wt_ygq", ".wt_yam", ".wt_yaq", ".wt_yg", ".wt_y") := NA_real_]
  dt[avwt$YAGM, on = .(YEAR, AREA2, GEAR, MONTH), .wt_yagm := i.AVE_WT]
  dt[avwt$YGM,  on = .(YEAR, GEAR, MONTH),        .wt_ygm  := i.AVE_WT]
  dt[avwt$YGQ,  on = .(YEAR, GEAR, QUARTER),      .wt_ygq  := i.AVE_WT]
  dt[avwt$YAM,  on = .(YEAR, AREA2, MONTH),       .wt_yam  := i.AVE_WT]
  dt[avwt$YAQ,  on = .(YEAR, AREA2, QUARTER),     .wt_yaq  := i.AVE_WT]
  dt[avwt$YG,   on = .(YEAR, GEAR),               .wt_yg   := i.AVE_WT]
  dt[avwt$Y,    on = .(YEAR),                     .wt_y    := i.AVE_WT]

  dt[, AVEWT := data.table::fcoalesce(.wt_yagm, .wt_ygm, .wt_ygq, .wt_yam, .wt_yaq, .wt_yg, .wt_y)]
  dt[, c(".wt_yagm", ".wt_ygm", ".wt_ygq", ".wt_yam", ".wt_yaq", ".wt_yg", ".wt_y") := NULL]
  dt
}

#' Resolve SQL template path from sql_dir, installed package inst/sql, or local checkout
#' @noRd
resolve_sql_path <- function(filename, sql_dir = NULL) {
  pkg_sql <- system.file("sql", filename, package = "fmacomp")
  candidates <- if (!is.null(sql_dir)) {
    file.path(sql_dir, filename)
  } else {
    c(
      if (nzchar(pkg_sql)) pkg_sql else character(0),
      file.path("inst", "sql", filename),
      file.path("sql", filename),
      file.path("SQL", filename),
      file.path("R", "SQL", filename),
      file.path("..", "SQL", filename)
    )
  }
  hit <- candidates[file.exists(candidates)]
  if (length(hit) == 0L) {
    stop("SQL file '", filename, "' not found. Checked: ", paste(candidates, collapse = ", "), call. = FALSE)
  }
  hit[[1L]]
}

#' Map Raw Fish Lengths onto Assessment Length Bins
#'
#' Maps raw length measurements onto sorted lower bin edges (`len_bins`) using
#' standard Stock Synthesis minus-group and plus-group tail clamping: lengths
#' `< min(len_bins)` map to `min(len_bins)`, lengths `>= max(len_bins)` map to
#' `max(len_bins)`, and intermediate lengths map to the largest bin edge `<= length`.
#'
#' @param lengths Numeric vector of fish lengths (cm).
#' @param len_bins Numeric vector of lower length-bin edges (e.g., `seq(0.5, 119.5, 1)`).
#'
#' @return Numeric vector of assigned length bins of the same length as `lengths`.
#' @export
#' @examples
#' map_to_len_bins(c(2, 41, 50, 125), len_bins = seq(10, 100, 10))
map_to_len_bins <- function(lengths, len_bins) {
  bins_sorted <- sort(unique(as.numeric(len_bins)))
  idx <- pmax(1L, findInterval(as.numeric(lengths), bins_sorted))
  bins_sorted[idx]
}

#' @noRd
calc_iss_from_replicates <- function(p_hat, P_boot) {
  B <- ncol(P_boot)
  if (is.null(B) || B < 2L || sum(p_hat) <= 0) {
    return(list(iss_hm = NA_real_, iss_vr = NA_real_))
  }
  # Multinomial single-fish dispersion per replicate: sum_k p_k^(b) * (1 - p_k^(b))
  num_b <- colSums(P_boot * (1.0 - P_boot))
  # Squared deviation from point estimate: sum_k (p_k^(b) - p_hat_k)^2
  den_b <- colSums((P_boot - p_hat)^2)

  valid <- num_b > 1e-12 & den_b >= 0
  if (!any(valid) || all(den_b[valid] <= 1e-15)) {
    return(list(iss_hm = NA_real_, iss_vr = NA_real_))
  }

  inv_ess <- den_b[valid] / num_b[valid]
  mean_inv <- mean(inv_ess)
  iss_hm <- if (mean_inv > 1e-15) 1.0 / mean_inv else NA_real_

  # Direct Variance-Ratio cross-check across replicates
  p_bar <- rowMeans(P_boot)
  var_k <- rowSums((P_boot - p_bar)^2) / (B - 1L)
  sum_var <- sum(var_k)
  num_vr <- sum(p_bar * (1.0 - p_bar))
  iss_vr <- if (sum_var > 1e-15 && num_vr > 1e-12) num_vr / sum_var else NA_real_

  list(iss_hm = iss_hm, iss_vr = iss_vr)
}

#' @noRd
draw_dirichlet_multinom_pos <- function(n_fish, q_pos, deff) {
  m <- length(q_pos)
  if (m <= 1L) return(1.0)
  n_int <- max(1L, as.integer(round(n_fish)))
  if (is.na(deff) || deff <= 1.0001) {
    return(as.numeric(stats::rmultinom(1L, size = n_int, prob = q_pos)) / n_int)
  }
  if (deff >= n_int) {
    # Overdispersion >= n_fish -> effective sample size <= 1 fish (alpha_0 -> 0+ limit)
    return(as.numeric(stats::rmultinom(1L, size = 1L, prob = q_pos)))
  }
  alpha0 <- (n_int - deff) / (deff - 1.0)
  g <- stats::rgamma(m, shape = pmax(1e-8, alpha0 * q_pos), rate = 1.0)
  sg <- sum(g)
  if (!is.finite(sg) || sg <= 0) {
    return(as.numeric(stats::rmultinom(1L, size = 1L, prob = q_pos)))
  }
  p_draw <- g / sg
  as.numeric(stats::rmultinom(1L, size = n_int, prob = p_draw)) / n_int
}

#' @noRd
estimate_borrowed_deff_hierarchy <- function(y_kept, cell_col = "CELL_ID", default_deff = 3.0) {
  dt <- data.table::copy(y_kept)
  dt[, QUARTER := (MONTH - 1L) %/% 3L + 1L]

  # Haul-level totals & within-haul proportions
  haul_cells <- dt[, .(
    FREQ = sum(SUM_FREQUENCY)
  ), by = .(YEAR, GEAR, QUARTER, AREA2, MONTH, STRATA, VESSEL_UID, HAUL_UID,
            YAGMH_SNUM, YAGMH_SFREQ, YAGM_NVESSEL, CELL = get(cell_col))]
  haul_cells[, Q_HAUL := FREQ / YAGMH_SFREQ]

  mv <- haul_cells[YAGM_NVESSEL >= 2L]
  if (nrow(mv) == 0L) {
    return(list(YGQ = NULL, YG = NULL, G = NULL, global = default_deff))
  }

  # Within-fish SRS-like variance contribution per haul: sum_k q_hk (1 - q_hk) / n_h
  u_h <- unique(mv[, .(YEAR, GEAR, QUARTER, STRATA, VESSEL_UID, HAUL_UID, YAGMH_SNUM, YAGMH_SFREQ)], by = "HAUL_UID")
  h_disp <- mv[, .(H_DISP = sum(Q_HAUL * (1.0 - Q_HAUL)) / YAGMH_SFREQ[[1L]]), by = .(HAUL_UID)]
  u_h <- merge(u_h, h_disp, by = "HAUL_UID")
  u_h[, W_HAUL_S := YAGMH_SNUM / sum(YAGMH_SNUM), by = .(STRATA, YEAR)]
  v_within_dt <- u_h[, .(
    V_WITHIN = sum((W_HAUL_S^2) * H_DISP),
    N_FISH_S = sum(YAGMH_SFREQ),
    V_COUNT  = data.table::uniqueN(VESSEL_UID)
  ), by = .(YEAR, GEAR, QUARTER, STRATA)]

  # Vessel-level catch-weighted proportions q_{s,v,k}
  ves_tot <- u_h[, .(VES_SNUM = sum(YAGMH_SNUM)), by = .(YEAR, STRATA, VESSEL_UID)]
  mv_v <- mv[, .(VES_CELL_NUM = sum(YAGMH_SNUM * Q_HAUL)),
             by = .(YEAR, GEAR, QUARTER, STRATA, VESSEL_UID, CELL)]
  mv_v <- merge(mv_v, ves_tot, by = c("YEAR", "STRATA", "VESSEL_UID"))
  mv_v[, Q_VES := VES_CELL_NUM / VES_SNUM]

  # Stratum-level catch-weighted proportions q_{s,k}
  str_tot <- ves_tot[, .(STR_SNUM = sum(VES_SNUM)), by = .(YEAR, STRATA)]
  ves_w <- merge(ves_tot, str_tot, by = c("YEAR", "STRATA"))
  ves_w[, W_VES := VES_SNUM / STR_SNUM]

  str_q <- merge(mv_v, ves_w[, .(YEAR, STRATA, VESSEL_UID, W_VES)],
                 by = c("YEAR", "STRATA", "VESSEL_UID"))[
    , .(Q_STR = sum(W_VES * Q_VES)), by = .(YEAR, STRATA, CELL)
  ]

  # Full vessel x observed-cell grid within each stratum so 0-cells in a vessel contribute (0 - Q_STR)^2
  str_ves_grid <- ves_w[, .(VESSEL_UID = VESSEL_UID, W_VES = W_VES), by = .(YEAR, STRATA)]
  full_vc <- merge(str_ves_grid, str_q, by = c("YEAR", "STRATA"), allow.cartesian = TRUE)
  full_vc <- merge(full_vc, mv_v[, .(YEAR, STRATA, VESSEL_UID, CELL, Q_VES)],
                   by = c("YEAR", "STRATA", "VESSEL_UID", "CELL"), all.x = TRUE)
  full_vc[is.na(Q_VES), Q_VES := 0.0]

  v_bet_dt <- full_vc[, .(
    SUM_W2_DIFF2 = sum((W_VES^2) * ((Q_VES - Q_STR)^2))
  ), by = .(YEAR, STRATA)]
  v_srs_dt <- str_q[, .(
    SUM_Q_1MQ = sum(Q_STR * (1.0 - Q_STR))
  ), by = .(YEAR, STRATA)]

  s_deff <- merge(v_within_dt, v_bet_dt, by = c("YEAR", "STRATA"))
  s_deff <- merge(s_deff, v_srs_dt, by = c("YEAR", "STRATA"))
  s_deff <- s_deff[SUM_Q_1MQ > 1e-12]
  if (nrow(s_deff) == 0L) {
    return(list(YGQ = NULL, YG = NULL, G = NULL, global = default_deff))
  }

  s_deff[, V_BETWEEN := (V_COUNT / (V_COUNT - 1.0)) * SUM_W2_DIFF2]
  s_deff[, V_SRS := SUM_Q_1MQ / N_FISH_S]
  # Cap single-stratum noisy ratios at 100 while enforcing >= 1.0
  s_deff[, DEFF_S := pmin(100.0, pmax(1.0, (V_BETWEEN + V_WITHIN) / V_SRS))]

  list(
    YGQ    = s_deff[, .(DEFF = stats::weighted.mean(DEFF_S, N_FISH_S)), by = .(YEAR, GEAR, QUARTER)],
    YG     = s_deff[, .(DEFF = stats::weighted.mean(DEFF_S, N_FISH_S)), by = .(YEAR, GEAR)],
    G      = s_deff[, .(DEFF = stats::weighted.mean(DEFF_S, N_FISH_S)), by = .(GEAR)],
    global = s_deff[, stats::weighted.mean(DEFF_S, N_FISH_S)]
  )
}

#' @noRd
lookup_stratum_deff <- function(strata_dt, deff_hier, default_deff = 3.0) {
  s <- data.table::copy(strata_dt)
  s[, QUARTER := (MONTH - 1L) %/% 3L + 1L]
  s[, c(".d1", ".d2", ".d3") := NA_real_]
  if (!is.null(deff_hier$YGQ)) s[deff_hier$YGQ, on = .(YEAR, GEAR, QUARTER), .d1 := i.DEFF]
  if (!is.null(deff_hier$YG))  s[deff_hier$YG,  on = .(YEAR, GEAR),          .d2 := i.DEFF]
  if (!is.null(deff_hier$G))   s[deff_hier$G,   on = .(GEAR),                .d3 := i.DEFF]
  glob <- if (!is.null(deff_hier$global) && is.finite(deff_hier$global)) deff_hier$global else default_deff
  s[, DEFF_BORROW := data.table::fcoalesce(.d1, .d2, .d3, as.numeric(glob))]
  s$DEFF_BORROW
}

#' @noRd
run_three_stage_bootstrap <- function(
  y_kept,
  CATCHT4,
  LF1,
  LF1.1,
  target_bins,
  SEX,
  AGE = FALSE,
  ages = NULL,
  AF1 = NULL,
  AF1.1 = NULL,
  min_age = 0L,
  max_age = 14L,
  alk_by_gear = TRUE,
  alk_bin_fallback_cm = 5L,
  boot_n = 500L,
  boot_seed = NULL,
  default_deff = 3.0
) {
  if (!is.null(boot_seed)) set.seed(as.integer(boot_seed))
  B <- as.integer(boot_n)
  use_sex <- isTRUE(SEX)

  # Map output cells (1..n_cells) matching exact ordering of LF1 / LF1.1
  sexs <- c("1", "2", "3")
  K_bins <- length(target_bins)
  bin_map <- stats::setNames(seq_along(target_bins), as.character(target_bins))

  yk <- data.table::copy(y_kept)
  yk[, BIN_IDX := bin_map[as.character(LEN_BIN)]]
  if (!use_sex) {
    n_cells <- K_bins
    yk[, CELL_ID := BIN_IDX]
  } else {
    n_cells <- 3L * K_bins
    yk[, SEX_IDX := match(SEX, sexs)]
    yk[, CELL_ID := (SEX_IDX - 1L) * K_bins + BIN_IDX]
  }

  # Track 1-cm raw cells if AGE = TRUE
  max_raw_len <- as.integer(ceiling(max(c(yk$LENGTH, if (!is.null(ages) && nrow(ages) > 0L) ages$LENGTH else 1))))
  if (AGE) {
    yk[, RAW_LEN_INT := pmax(1L, pmin(max_raw_len, as.integer(round(LENGTH))))]
    n_raw_cells <- if (!use_sex) max_raw_len else 3L * max_raw_len
    if (!use_sex) {
      yk[, RAW_CELL_ID := RAW_LEN_INT]
    } else {
      yk[, RAW_CELL_ID := (match(SEX, sexs) - 1L) * max_raw_len + RAW_LEN_INT]
    }
  }

  # Estimate empirical cluster overdispersion (`deff`) for Option A borrowing on V=1 / H=1 strata
  deff_hier <- estimate_borrowed_deff_hierarchy(yk, cell_col = "CELL_ID", default_deff = default_deff)

  # Pre-index strata, vessels, and hauls into compact R lists for fast C-level inner loop
  yk[, STRATUM_KEY := paste(YEAR, AREA2, GEAR, MONTH, sep = "_")]
  strata_meta <- unique(
    yk[, .(STRATUM_KEY, YEAR, AREA2, GEAR, MONTH, YAGM_TONS, YAGM_TNUM, YAGM_NHAUL, YAGM_NVESSEL)],
    by = "STRATUM_KEY"
  )
  data.table::setorder(strata_meta, YEAR, GEAR, AREA2, MONTH)
  strata_meta[, S_IDX := .I]
  strata_meta[, DEFF_BORROW := lookup_stratum_deff(strata_meta, deff_hier, default_deff = default_deff)]

  yk <- merge(yk, strata_meta[, .(STRATUM_KEY, S_IDX)], by = "STRATUM_KEY")

  hauls_dt <- unique(
    yk[, .(S_IDX, YEAR, GEAR, VESSEL_UID, HAUL_UID, YAGMH_STONS, YAGMH_SNUM, YAGMH_SFREQ)],
    by = c("S_IDX", "HAUL_UID")
  )
  data.table::setorder(hauls_dt, S_IDX, VESSEL_UID, HAUL_UID)
  hauls_dt[, H_IDX := .I]
  n_total_hauls <- nrow(hauls_dt)

  yk <- merge(yk, hauls_dt[, .(S_IDX, HAUL_UID, H_IDX)], by = c("S_IDX", "HAUL_UID"))

  haul_bin_split <- split(yk[, .(CELL_ID, SUM_FREQUENCY)], yk$H_IDX)
  haul_cells_idx <- vector("list", n_total_hauls)
  haul_cells_prb <- vector("list", n_total_hauls)
  for (h in seq_len(n_total_hauls)) {
    sub <- haul_bin_split[[as.character(h)]]
    agg <- sub[, .(F = sum(SUM_FREQUENCY)), by = .(CELL_ID)]
    haul_cells_idx[[h]] <- agg$CELL_ID
    haul_cells_prb[[h]] <- agg$F / sum(agg$F)
  }

  if (AGE) {
    haul_raw_split <- split(yk[, .(RAW_CELL_ID, SUM_FREQUENCY)], yk$H_IDX)
    haul_raw_idx <- vector("list", n_total_hauls)
    haul_raw_prb <- vector("list", n_total_hauls)
    for (h in seq_len(n_total_hauls)) {
      sub <- haul_raw_split[[as.character(h)]]
      agg <- sub[, .(F = sum(SUM_FREQUENCY)), by = .(RAW_CELL_ID)]
      haul_raw_idx[[h]] <- agg$RAW_CELL_ID
      haul_raw_prb[[h]] <- agg$F / sum(agg$F)
    }
  }

  h_snum  <- hauls_dt$YAGMH_SNUM
  h_stons <- hauls_dt$YAGMH_STONS
  h_sfreq <- hauls_dt$YAGMH_SFREQ

  n_strata <- nrow(strata_meta)
  str_vessels <- vector("list", n_strata)
  str_obs_idx <- vector("list", n_strata)
  str_obs_prb <- vector("list", n_strata)
  str_raw_idx <- if (AGE) vector("list", n_strata) else NULL
  str_raw_prb <- if (AGE) vector("list", n_strata) else NULL
  str_nfish   <- integer(n_strata)

  hauls_by_s <- split(hauls_dt, hauls_dt$S_IDX)
  for (s in seq_len(n_strata)) {
    hs <- hauls_by_s[[as.character(s)]]
    v_split <- split(hs$H_IDX, hs$VESSEL_UID)
    str_vessels[[s]] <- v_split
    str_nfish[s] <- as.integer(sum(hs$YAGMH_SFREQ))

    if (length(v_split) == 1L) {
      h_ids <- hs$H_IDX
      acc <- numeric(n_cells)
      for (hh in h_ids) {
        acc[haul_cells_idx[[hh]]] <- acc[haul_cells_idx[[hh]]] + h_snum[hh] * haul_cells_prb[[hh]]
      }
      nz <- which(acc > 0)
      str_obs_idx[[s]] <- nz
      str_obs_prb[[s]] <- acc[nz] / sum(acc[nz])

      if (AGE) {
        acc_r <- numeric(n_raw_cells)
        for (hh in h_ids) {
          acc_r[haul_raw_idx[[hh]]] <- acc_r[haul_raw_idx[[hh]]] + h_snum[hh] * haul_raw_prb[[hh]]
        }
        nz_r <- which(acc_r > 0)
        str_raw_idx[[s]] <- nz_r
        str_raw_prb[[s]] <- acc_r[nz_r] / sum(acc_r[nz_r])
      }
    }
  }

  years_vec <- sort(unique(strata_meta$YEAR))
  n_years <- length(years_vec)
  s_year_idx <- match(strata_meta$YEAR, years_vec)

  yg_meta <- unique(strata_meta[, .(YEAR, GEAR)])
  data.table::setorder(yg_meta, YEAR, GEAR)
  yg_meta[, YG_IDX := .I]
  n_yg <- nrow(yg_meta)
  strata_meta <- merge(strata_meta, yg_meta, by = c("YEAR", "GEAR"), sort = FALSE)
  data.table::setorder(strata_meta, S_IDX)
  s_yg_idx   <- strata_meta$YG_IDX
  s_tons     <- strata_meta$YAGM_TONS
  s_tnum_obs <- strata_meta$YAGM_TNUM
  s_deff     <- strata_meta$DEFF_BORROW

  boot_y  <- lapply(seq_len(n_years), function(i) matrix(0.0, nrow = n_cells, ncol = B))
  boot_yg <- lapply(seq_len(n_yg),    function(i) matrix(0.0, nrow = n_cells, ncol = B))

  # Pre-index fast matrix-based 3-stage Age hierarchy (`Vessel -> Haul -> Otolith`) if AGE = TRUE
  has_age_boot <- AGE && !is.null(ages) && nrow(ages) > 0L && !is.null(AF1) && nrow(AF1) > 0L
  if (has_age_boot) {
    age_vec <- seq.int(as.integer(min_age), as.integer(max_age))
    K_ages <- length(age_vec)
    n_age_cells <- if (!use_sex) K_ages else 3L * K_ages
    bw <- max(1L, as.integer(alk_bin_fallback_cm))
    l_to_coarse <- as.integer(floor(seq_len(max_raw_len) / bw)) + 1L
    n_coarse <- max(l_to_coarse)

    ages_idx_dt <- data.table::copy(ages)
    if (!"VESSEL_UID" %in% names(ages_idx_dt)) ages_idx_dt[, VESSEL_UID := HAUL_UID]
    ages_idx_dt[, `:=`(
      LEN_INT = pmax(1L, pmin(max_raw_len, as.integer(round(LENGTH)))),
      SEX_INT = match(SEX, sexs),
      AGE_INT = match(AGE_BIN, age_vec)
    )]
    ages_idx_dt <- ages_idx_dt[!is.na(AGE_INT) & !is.na(SEX_INT)]

    af_years <- sort(unique(AF1$YEAR))
    boot_ay <- stats::setNames(
      lapply(af_years, function(yr) matrix(0.0, nrow = n_age_cells, ncol = B)),
      as.character(af_years)
    )
    af_yg_meta <- unique(AF1.1[, .(YEAR, GEAR)])
    data.table::setorder(af_yg_meta, YEAR, GEAR)
    af_yg_keys <- paste(af_yg_meta$YEAR, af_yg_meta$GEAR, sep = "_")
    boot_ayg <- stats::setNames(
      lapply(af_yg_keys, function(k) matrix(0.0, nrow = n_age_cells, ncol = B)),
      af_yg_keys
    )

    age_by_year <- lapply(stats::setNames(af_years, as.character(af_years)), function(yr) {
      sub_y <- ages_idx_dt[YEAR == yr]
      g_list <- lapply(split(sub_y, sub_y$GEAR), function(gdt) {
        h_agg <- gdt[, .(CNT = .N), by = .(VESSEL_UID, HAUL_UID, LEN_INT, SEX_INT, AGE_INT)]
        u_h <- unique(h_agg[, .(VESSEL_UID, HAUL_UID)])
        u_h[, AH_IDX := .I]
        h_agg <- merge(h_agg, u_h, by = c("VESSEL_UID", "HAUL_UID"))
        h_sp <- split(h_agg, h_agg$AH_IDX)
        nh <- nrow(u_h)
        h_len <- vector("list", nh)
        h_sex <- vector("list", nh)
        h_age <- vector("list", nh)
        h_prb <- vector("list", nh)
        h_tot <- integer(nh)
        for (i in seq_len(nh)) {
          hi_dt <- h_sp[[as.character(i)]]
          h_len[[i]] <- hi_dt$LEN_INT
          h_sex[[i]] <- hi_dt$SEX_INT
          h_age[[i]] <- hi_dt$AGE_INT
          tot_i <- sum(hi_dt$CNT)
          h_tot[i] <- tot_i
          h_prb[[i]] <- hi_dt$CNT / tot_i
        }
        v_split <- split(u_h$AH_IDX, u_h$VESSEL_UID)
        list(v_split = v_split, h_len = h_len, h_sex = h_sex, h_age = h_age, h_prb = h_prb, h_tot = h_tot)
      })
      list(
        yr_idx_in_lf  = match(yr, years_vec),
        yg_rows_in_af = which(af_yg_meta$YEAR == yr),
        gears         = g_list
      )
    })

    norm_alk_with_fallback <- function(cnt_mat, fb_prob_mat = NULL) {
      rs <- rowSums(cnt_mat)
      out <- matrix(0.0, nrow = nrow(cnt_mat), ncol = ncol(cnt_mat))
      pos <- rs > 0
      if (any(pos)) out[pos, ] <- cnt_mat[pos, , drop = FALSE] / rs[pos]
      if (!is.null(fb_prob_mat) && any(!pos)) {
        out[!pos, ] <- fb_prob_mat[!pos, , drop = FALSE]
      }
      out
    }
  }

  ## --- Main Bootstrap Loop (b = 1 .. B) ---
  for (b in seq_len(B)) {
    y_mat  <- matrix(0.0, nrow = n_cells, ncol = n_years)
    yg_mat <- matrix(0.0, nrow = n_cells, ncol = n_yg)
    if (has_age_boot) {
      y_raw_mat  <- matrix(0.0, nrow = n_raw_cells, ncol = n_years)
      yg_raw_mat <- matrix(0.0, nrow = n_raw_cells, ncol = n_yg)
    }

    for (s in seq_len(n_strata)) {
      v_list <- str_vessels[[s]]
      V_s <- length(v_list)
      yi <- s_year_idx[s]
      gi <- s_yg_idx[s]

      if (V_s >= 2L) {
        u_v <- as.integer(stats::rmultinom(1L, size = V_s, prob = rep.int(1.0 / V_s, V_s)))
        sel_v <- which(u_v > 0L)

        q_s_num <- numeric(n_cells)
        if (has_age_boot) q_raw_num <- numeric(n_raw_cells)
        tot_snum  <- 0.0
        tot_stons <- 0.0

        for (vi in sel_v) {
          h_vec <- v_list[[vi]]
          H_sv <- length(h_vec)
          m_h <- if (H_sv == 1L) {
            u_v[vi]
          } else {
            as.integer(stats::rmultinom(1L, size = u_v[vi] * H_sv, prob = rep.int(1.0 / H_sv, H_sv)))
          }

          for (hi in which(m_h > 0L)) {
            hh <- h_vec[hi]
            mult <- m_h[hi]
            w_num <- mult * h_snum[hh]
            tot_snum  <- tot_snum  + w_num
            tot_stons <- tot_stons + mult * h_stons[hh]

            draw_size <- as.integer(mult * h_sfreq[hh])
            idx_c <- haul_cells_idx[[hh]]
            prb_c <- haul_cells_prb[[hh]]
            q_h_b <- if (length(idx_c) == 1L) {
              1.0
            } else {
              as.numeric(stats::rmultinom(1L, size = draw_size, prob = prb_c)) / draw_size
            }
            q_s_num[idx_c] <- q_s_num[idx_c] + w_num * q_h_b

            if (has_age_boot) {
              idx_r <- haul_raw_idx[[hh]]
              prb_r <- haul_raw_prb[[hh]]
              if (!use_sex && identical(target_bins, as.numeric(seq_len(max_raw_len)))) {
                q_raw_num[idx_r] <- q_raw_num[idx_r] + w_num * q_h_b
              } else {
                q_hr_b <- if (length(idx_r) == 1L) {
                  1.0
                } else {
                  as.numeric(stats::rmultinom(1L, size = draw_size, prob = prb_r)) / draw_size
                }
                q_raw_num[idx_r] <- q_raw_num[idx_r] + w_num * q_hr_b
              }
            }
          }
        }

        q_s <- q_s_num / tot_snum
        ave_wt_b <- if (tot_stons > 0 && tot_snum > 0) (tot_stons * 1000.0) / tot_snum else NA_real_
        tnum_b <- if (!is.na(ave_wt_b) && ave_wt_b > 0) s_tons[s] / (ave_wt_b / 1000.0) else s_tnum_obs[s]

        y_mat[, yi]  <- y_mat[, yi]  + tnum_b * q_s
        yg_mat[, gi] <- yg_mat[, gi] + tnum_b * q_s

        if (has_age_boot) {
          q_s_raw <- q_raw_num / tot_snum
          y_raw_mat[, yi]  <- y_raw_mat[, yi]  + tnum_b * q_s_raw
          yg_raw_mat[, gi] <- yg_raw_mat[, gi] + tnum_b * q_s_raw
        }
      } else {
        h_vec <- v_list[[1L]]
        H_sv <- length(h_vec)
        deff_b <- s_deff[s]

        if (H_sv == 1L) {
          idx_s <- str_obs_idx[[s]]
          q_pos_b <- draw_dirichlet_multinom_pos(str_nfish[s], str_obs_prb[[s]], deff_b)
          y_mat[idx_s, yi]  <- y_mat[idx_s, yi]  + s_tnum_obs[s] * q_pos_b
          yg_mat[idx_s, gi] <- yg_mat[idx_s, gi] + s_tnum_obs[s] * q_pos_b

          if (has_age_boot) {
            idx_sr <- str_raw_idx[[s]]
            q_rpos_b <- draw_dirichlet_multinom_pos(str_nfish[s], str_raw_prb[[s]], deff_b)
            y_raw_mat[idx_sr, yi]  <- y_raw_mat[idx_sr, yi]  + s_tnum_obs[s] * q_rpos_b
            yg_raw_mat[idx_sr, gi] <- yg_raw_mat[idx_sr, gi] + s_tnum_obs[s] * q_rpos_b
          }
        } else {
          m_h <- as.integer(stats::rmultinom(1L, size = H_sv, prob = rep.int(1.0 / H_sv, H_sv)))
          q_s_num <- numeric(n_cells)
          if (has_age_boot) q_raw_num <- numeric(n_raw_cells)
          tot_snum  <- 0.0
          tot_stons <- 0.0

          for (hi in which(m_h > 0L)) {
            hh <- h_vec[hi]
            mult <- m_h[hi]
            w_num <- mult * h_snum[hh]
            tot_snum  <- tot_snum  + w_num
            tot_stons <- tot_stons + mult * h_stons[hh]

            idx_c <- haul_cells_idx[[hh]]
            q_h_b <- draw_dirichlet_multinom_pos(mult * h_sfreq[hh], haul_cells_prb[[hh]], sqrt(deff_b))
            q_s_num[idx_c] <- q_s_num[idx_c] + w_num * q_h_b

            if (has_age_boot) {
              idx_r <- haul_raw_idx[[hh]]
              q_hr_b <- draw_dirichlet_multinom_pos(mult * h_sfreq[hh], haul_raw_prb[[hh]], sqrt(deff_b))
              q_raw_num[idx_r] <- q_raw_num[idx_r] + w_num * q_hr_b
            }
          }
          q_s <- q_s_num / tot_snum
          ave_wt_b <- if (tot_stons > 0 && tot_snum > 0) (tot_stons * 1000.0) / tot_snum else NA_real_
          tnum_b <- if (!is.na(ave_wt_b) && ave_wt_b > 0) s_tons[s] / (ave_wt_b / 1000.0) else s_tnum_obs[s]

          y_mat[, yi]  <- y_mat[, yi]  + tnum_b * q_s
          yg_mat[, gi] <- yg_mat[, gi] + tnum_b * q_s

          if (has_age_boot) {
            q_s_raw <- q_raw_num / tot_snum
            y_raw_mat[, yi]  <- y_raw_mat[, yi]  + tnum_b * q_s_raw
            yg_raw_mat[, gi] <- yg_raw_mat[, gi] + tnum_b * q_s_raw
          }
        }
      }
    }

    for (yi in seq_len(n_years)) {
      cs <- sum(y_mat[, yi])
      if (cs > 0) boot_y[[yi]][, b] <- y_mat[, yi] / cs
    }
    for (gi in seq_len(n_yg)) {
      cs <- sum(yg_mat[, gi])
      if (cs > 0) boot_yg[[gi]][, b] <- yg_mat[, gi] / cs
    }

    if (has_age_boot) {
      for (yi in seq_len(n_years)) {
        cs <- sum(y_raw_mat[, yi])
        if (cs > 0) y_raw_mat[, yi] <- y_raw_mat[, yi] / cs
      }
      for (gi in seq_len(n_yg)) {
        cs <- sum(yg_raw_mat[, gi])
        if (cs > 0) yg_raw_mat[, gi] <- yg_raw_mat[, gi] / cs
      }

      for (yr_c in names(age_by_year)) {
        y_info <- age_by_year[[yr_c]]
        yi_lf <- y_info$yr_idx_in_lf
        if (is.na(yi_lf)) next

        cnt_y  <- matrix(0.0, nrow = max_raw_len, ncol = K_ages)
        cnt_yc <- matrix(0.0, nrow = n_coarse,    ncol = K_ages)
        if (use_sex) {
          cnt_ys <- list(
            matrix(0.0, nrow = max_raw_len, ncol = K_ages),
            matrix(0.0, nrow = max_raw_len, ncol = K_ages)
          )
        }
        cnt_yg  <- list()
        cnt_ygs <- list()

        for (gr_name in names(y_info$gears)) {
          gobj <- y_info$gears[[gr_name]]
          V_a <- length(gobj$v_split)
          u_va <- if (V_a == 1L) 1L else as.integer(stats::rmultinom(1L, size = V_a, prob = rep.int(1.0 / V_a, V_a)))

          mat_g <- matrix(0.0, nrow = max_raw_len, ncol = K_ages)
          if (use_sex) {
            mat_gs <- list(
              matrix(0.0, nrow = max_raw_len, ncol = K_ages),
              matrix(0.0, nrow = max_raw_len, ncol = K_ages)
            )
          }

          for (vi in which(u_va > 0L)) {
            h_ids <- gobj$v_split[[vi]]
            H_va <- length(h_ids)
            m_ha <- if (H_va == 1L) {
              u_va[vi]
            } else {
              as.integer(stats::rmultinom(1L, size = u_va[vi] * H_va, prob = rep.int(1.0 / H_va, H_va)))
            }
            for (hi in which(m_ha > 0L)) {
              ah <- h_ids[hi]
              draw_n <- as.integer(m_ha[hi] * gobj$h_tot[ah])
              prb_a <- gobj$h_prb[[ah]]
              cnt_draw <- if (length(prb_a) == 1L) {
                draw_n
              } else {
                as.integer(stats::rmultinom(1L, size = draw_n, prob = prb_a))
              }
              ls_v <- gobj$h_len[[ah]]
              as_v <- gobj$h_age[[ah]]
              sx_v <- gobj$h_sex[[ah]]
              for (ci in which(cnt_draw > 0L)) {
                ll <- ls_v[ci]
                aa <- as_v[ci]
                cc <- cnt_draw[ci]
                mat_g[ll, aa] <- mat_g[ll, aa] + cc
                if (use_sex && sx_v[ci] <= 2L) {
                  mat_gs[[sx_v[ci]]][ll, aa] <- mat_gs[[sx_v[ci]]][ll, aa] + cc
                }
              }
            }
          }

          cnt_y <- cnt_y + mat_g
          cnt_yg[[gr_name]] <- mat_g
          if (use_sex) {
            cnt_ys[[1L]] <- cnt_ys[[1L]] + mat_gs[[1L]]
            cnt_ys[[2L]] <- cnt_ys[[2L]] + mat_gs[[2L]]
            cnt_ygs[[gr_name]] <- mat_gs
          }
        }

        for (ll in seq_len(max_raw_len)) {
          rs_l <- sum(cnt_y[ll, ])
          if (rs_l > 0) {
            cc_idx <- l_to_coarse[ll]
            cnt_yc[cc_idx, ] <- cnt_yc[cc_idx, ] + cnt_y[ll, ]
          }
        }
        prob_yc_by_c <- norm_alk_with_fallback(cnt_yc, NULL)
        prob_yc_expanded <- prob_yc_by_c[l_to_coarse, , drop = FALSE]
        prob_y <- norm_alk_with_fallback(cnt_y, prob_yc_expanded)

        if (!use_sex) {
          v_a <- as.numeric(crossprod(y_raw_mat[, yi_lf], prob_y))
          sa <- sum(v_a)
          if (sa > 0) boot_ay[[yr_c]][, b] <- v_a / sa
        } else {
          prob_ys1 <- norm_alk_with_fallback(cnt_ys[[1L]], prob_y)
          prob_ys2 <- norm_alk_with_fallback(cnt_ys[[2L]], prob_y)
          v1 <- as.numeric(crossprod(y_raw_mat[1:max_raw_len, yi_lf], prob_ys1))
          v2 <- as.numeric(crossprod(y_raw_mat[(max_raw_len + 1L):(2L * max_raw_len), yi_lf], prob_ys2))
          v3 <- as.numeric(crossprod(y_raw_mat[(2L * max_raw_len + 1L):(3L * max_raw_len), yi_lf], prob_y))
          va_all <- c(v1, v2, v3)
          sa <- sum(va_all)
          if (sa > 0) boot_ay[[yr_c]][, b] <- va_all / sa
        }

        for (r_i in y_info$yg_rows_in_af) {
          gr_c <- af_yg_meta$GEAR[r_i]
          key_c <- af_yg_keys[r_i]
          gi_lf <- yg_meta[YEAR == as.integer(yr_c) & GEAR == gr_c, YG_IDX]
          if (length(gi_lf) == 0L) next

          prob_g_base <- if (alk_by_gear && !is.null(cnt_yg[[gr_c]])) {
            norm_alk_with_fallback(cnt_yg[[gr_c]], prob_y)
          } else {
            prob_y
          }

          if (!use_sex) {
            vg <- as.numeric(crossprod(yg_raw_mat[, gi_lf], prob_g_base))
            sg <- sum(vg)
            if (sg > 0) boot_ayg[[key_c]][, b] <- vg / sg
          } else {
            prob_ys1 <- norm_alk_with_fallback(cnt_ys[[1L]], prob_y)
            prob_ys2 <- norm_alk_with_fallback(cnt_ys[[2L]], prob_y)
            if (alk_by_gear && !is.null(cnt_ygs[[gr_c]])) {
              fb1 <- norm_alk_with_fallback(cnt_yg[[gr_c]], prob_ys1)
              fb2 <- norm_alk_with_fallback(cnt_yg[[gr_c]], prob_ys2)
              pg1 <- norm_alk_with_fallback(cnt_ygs[[gr_c]][[1L]], fb1)
              pg2 <- norm_alk_with_fallback(cnt_ygs[[gr_c]][[2L]], fb2)
            } else {
              pg1 <- prob_ys1
              pg2 <- prob_ys2
            }
            vg1 <- as.numeric(crossprod(yg_raw_mat[1:max_raw_len, gi_lf], pg1))
            vg2 <- as.numeric(crossprod(yg_raw_mat[(max_raw_len + 1L):(2L * max_raw_len), gi_lf], pg2))
            vg3 <- as.numeric(crossprod(yg_raw_mat[(2L * max_raw_len + 1L):(3L * max_raw_len), gi_lf], prob_g_base))
            vg_all <- c(vg1, vg2, vg3)
            sg <- sum(vg_all)
            if (sg > 0) boot_ayg[[key_c]][, b] <- vg_all / sg
          }
        }
      }
    }
  }

  ## --- Populate BootESS (Harmonic Mean) & BootESS_VR on Length & Age Tables ---
  iss_y_rows <- lapply(seq_len(n_years), function(yi) {
    yr <- years_vec[yi]
    p_hat <- LF1[YEAR == yr]$FREQ
    iss <- calc_iss_from_replicates(p_hat, boot_y[[yi]])
    data.table::data.table(YEAR = yr, BootESS_NEW = iss$iss_hm, BootESS_VR = iss$iss_vr)
  })
  iss_y_dt <- data.table::rbindlist(iss_y_rows)

  LF1[iss_y_dt, on = "YEAR", `:=`(BootESS = i.BootESS_NEW, BootESS_VR = i.BootESS_VR)]

  iss_yg_rows <- lapply(seq_len(n_yg), function(gi) {
    yr <- yg_meta$YEAR[gi]
    gr <- yg_meta$GEAR[gi]
    if (!use_sex) {
      p_hat <- LF1.1[YEAR == yr & GEAR == gr]$FREQ
    } else {
      full_g <- data.table::CJ(SEX = sexs, LENGTH = target_bins)
      full_g <- merge(full_g, LF1.1[YEAR == yr & GEAR == gr, .(SEX, LENGTH, FREQ)],
                      by = c("SEX", "LENGTH"), all.x = TRUE)
      full_g[is.na(FREQ), FREQ := 0.0]
      data.table::setorder(full_g, SEX, LENGTH)
      p_hat <- full_g$FREQ
    }
    iss <- calc_iss_from_replicates(p_hat, boot_yg[[gi]])
    data.table::data.table(YEAR = yr, GEAR = gr, BootESS_NEW = iss$iss_hm, BootESS_VR = iss$iss_vr)
  })
  iss_yg_dt <- data.table::rbindlist(iss_yg_rows)

  LF1.1[iss_yg_dt, on = c("YEAR", "GEAR"), `:=`(BootESS = i.BootESS_NEW, BootESS_VR = i.BootESS_VR)]

  if (has_age_boot) {
    iss_ay_rows <- lapply(names(boot_ay), function(yr_c) {
      yr <- as.integer(yr_c)
      p_hat <- AF1[YEAR == yr]$FREQ
      iss <- calc_iss_from_replicates(p_hat, boot_ay[[yr_c]])
      data.table::data.table(YEAR = yr, BootESS_AGE = iss$iss_hm, BootESS_AGE_VR = iss$iss_vr)
    })
    iss_ay_dt <- data.table::rbindlist(iss_ay_rows)
    AF1[iss_ay_dt, on = "YEAR", `:=`(BootESS = i.BootESS_AGE, BootESS_VR = i.BootESS_AGE_VR)]

    iss_ayg_rows <- lapply(seq_len(nrow(af_yg_meta)), function(r_i) {
      yr <- af_yg_meta$YEAR[r_i]
      gr <- af_yg_meta$GEAR[r_i]
      key_c <- af_yg_keys[r_i]
      p_hat <- AF1.1[YEAR == yr & GEAR == gr]$FREQ
      iss <- calc_iss_from_replicates(p_hat, boot_ayg[[key_c]])
      data.table::data.table(YEAR = yr, GEAR = gr, BootESS_AGE = iss$iss_hm, BootESS_AGE_VR = iss$iss_vr)
    })
    iss_ayg_dt <- data.table::rbindlist(iss_ayg_rows)
    AF1.1[iss_ayg_dt, on = c("YEAR", "GEAR"), `:=`(BootESS = i.BootESS_AGE, BootESS_VR = i.BootESS_AGE_VR)]
  }

  list(
    LF1        = LF1,
    LF1.1      = LF1.1,
    AF1        = AF1,
    AF1.1      = AF1.1,
    deff_table = strata_meta[, .(YEAR, GEAR, AREA2, MONTH, YAGM_NHAUL, YAGM_NVESSEL, DEFF_BORROW)]
  )
}

#' Compute Catch-Weighted Length and Age Compositions from Pre-Assembled Tables
#'
#' Database-free mathematical estimator that computes single-fleet and multi-gear
#' catch-weighted fishery length compositions, optional two-stage Age-Length Key
#' (ALK) marginal age compositions, and 3-stage hierarchical bootstrap Input
#' Sample Sizes (`BootESS` and `BootESS_VR`).
#'
#' @param all_length_dt A `data.frame` or `data.table` of combined observer
#'   length records (`SPECIES`, `YEAR`, `GEAR`, `AREA2`, `AREA`, `MONTH`,
#'   `QUARTER`, `CRUISE`, `VES_AKR_ADFG`, `HAUL_JOIN`, `SEX`, `LENGTH`,
#'   `SUM_FREQUENCY`, `EXTRAPOLATED_WEIGHT`, `NUMB`, `SOURCE`).
#' @param catch_dt A `data.frame` or `data.table` of Blend/CAS catch tonnage
#'   records (`TONS`, `MONTH_WED`, `GEAR`, `YEAR`, `AREA`, `SOURCE`).
#' @param avwt_tables Named list of average-weight lookup tables produced by
#'   [build_avewt_hierarchy()].
#' @param species Observer species code(s) (e.g., `202` for Pacific cod).
#' @param SEX Logical; `FALSE` for combined-sex compositions, `TRUE` for
#'   sex-specific (`"1"` = F, `"2"` = M, `"3"` = U) compositions.
#' @param min_lengths Numeric minimum sampled lengths (`YAGM_SFREQ >= min_lengths`)
#'   required to retain a `(YEAR, AREA2, GEAR, MONTH)` stratum (default `30L`).
#' @param len_bins Optional numeric vector of lower length-bin edges (default
#'   `NULL`, which uses `1:max_len`).
#' @param AGE Logical; when `TRUE`, projects 1-cm catch-weighted length
#'   compositions through a hierarchical observer ALK using `age_dt`.
#' @param age_dt Optional `data.frame` or `data.table` of observer age specimens
#'   (`YEAR`, `GEAR`, `HAUL_JOIN`, `SEX`, `LENGTH`, `AGE`, and optional `CRUISE`,
#'   `VESSEL`, `SOURCE`).
#' @param min_age Integer minimum age retained (default `0L`).
#' @param max_age Integer plus-group age cap (`AGE >= max_age` pooled into
#'   `max_age`; default `20L`).
#' @param alk_by_gear Logical; if `TRUE` (default), stratifies by-gear ALK by
#'   `(YEAR, GEAR)` first before falling back to `YEAR`-pooled ALK.
#' @param alk_bin_fallback_cm Integer coarse length-bin width (cm) used as the
#'   terminal ALK fallback for unaged tail lengths (default `5L`).
#' @param boot_ess Logical; if `TRUE`, runs the 3-stage hierarchical bootstrap
#'   (`Vessel -> Haul -> Fish/Otolith`) with Option A Dirichlet-Multinomial
#'   variance borrowing on single-vessel/single-haul strata.
#' @param boot_n Integer number of bootstrap replicates (default `500L`).
#' @param boot_seed Optional integer random seed for exact bootstrap reproducibility.
#' @param default_deff Numeric fallback overdispersion design effect used only
#'   if zero multi-vessel strata exist across the dataset (default `3.0`).
#'
#' @return When `AGE = FALSE`, a 2-element `list(LF_single, LF_by_gear)` with
#'   `catch_coverage` and `borrowed_deff` attached as attributes. When `AGE = TRUE`,
#'   a named list containing `length_single`, `length_by_gear`, `age_single`,
#'   `age_by_gear`, `catch_coverage`, and `borrowed_deff`.
#' @export
#' @references
#' Hulson, P.-J. F., Hanselman, D. H., & Quinn, T. J. II (2012). Determining
#' effective sample size in integrated age-structured assessment models.
#' *ICES Journal of Marine Science*, 69(2), 281-292.
#'
#' McAllister, M. K., & Ianelli, J. N. (1997). Bayesian stock assessment using
#' catch-age data and the sampling - importance resampling algorithm.
#' *Canadian Journal of Fisheries and Aquatic Sciences*, 54(2), 284-300.
#'
#' Stewart, I. J., & Hamel, O. S. (2014). Bootstrapping of sample sizes for
#' length- or age-composition data used in stock assessments.
#' *Canadian Journal of Fisheries and Aquatic Sciences*, 71(4), 581-588.
compute_catch_compositions <- function(
  all_length_dt,
  catch_dt,
  avwt_tables,
  species,
  SEX = TRUE,
  min_lengths = 30L,
  len_bins = NULL,
  AGE = FALSE,
  age_dt = NULL,
  min_age = 0L,
  max_age = 14L,
  alk_by_gear = TRUE,
  alk_bin_fallback_cm = 5L,
  boot_ess = FALSE,
  boot_n = 500L,
  boot_seed = NULL,
  default_deff = 3.0
) {
  valid_gears <- c("POT", "TRW", "HAL")

  ## 1. Expand Blend/CAS catch tonnage (TONS) to total catch numbers (YAGM_TNUM)
  CATCHT <- data.table::as.data.table(data.table::copy(catch_dt))
  CATCHT <- CATCHT[TONS > 0 & GEAR %in% valid_gears]
  CATCHT[, `:=`(
    AREA    = as.numeric(AREA),
    YEAR    = as.integer(YEAR),
    MONTH   = as.integer(MONTH_WED)
  )]
  CATCHT[, QUARTER := (MONTH - 1L) %/% 3L + 1L]
  CATCHT[, AREA2 := trunc(AREA / 10) * 10]
  CATCHT[AREA2 == 500, AREA2 := 510]

  assign_avewt_inplace(CATCHT, avwt_tables)
  CATCHT[, NUMBER := TONS / (AVEWT / 1000)]
  CATCHT <- CATCHT[!is.na(NUMBER) & NUMBER > 0]

  CATCHT4 <- CATCHT[, .(YAGM_TONS = sum(TONS), YAGM_TNUM = sum(NUMBER)),
                    by = .(YEAR, GEAR, AREA2, MONTH)]
  CATCHT4[, `:=`(
    YAG_TONS = sum(YAGM_TONS),
    YAG_TNUM = sum(YAGM_TNUM)
  ), by = .(YEAR, AREA2, GEAR)]
  CATCHT4[, `:=`(
    YG_TONS  = sum(YAGM_TONS),
    YG_TNUM  = sum(YAGM_TNUM)
  ), by = .(YEAR, GEAR)]
  CATCHT4[, `:=`(
    Y_TONS   = sum(YAGM_TONS),
    Y_TNUM   = sum(YAGM_TNUM)
  ), by = .(YEAR)]

  ## 2. Prepare haul/offload length frequencies and UNBIASED haul-level stratum totals
  Length <- data.table::as.data.table(data.table::copy(all_length_dt))
  Length <- Length[
    GEAR %in% valid_gears &
      !is.na(LENGTH) & LENGTH > 0 &
      !is.na(SUM_FREQUENCY) & SUM_FREQUENCY > 0 &
      !is.na(NUMB) & NUMB > 0
  ]
  Length[, `:=`(
    SPECIES     = as.numeric(SPECIES),
    YEAR        = as.integer(YEAR),
    MONTH       = as.integer(MONTH),
    LENGTH      = as.numeric(LENGTH),
    SEX         = as.character(SEX),
    YAGMH_STONS = as.numeric(EXTRAPOLATED_WEIGHT) / 1000,
    YAGMH_SNUM  = as.numeric(NUMB),
    HAUL_UID    = paste0(SOURCE, "_", CRUISE, "_", HAUL_JOIN)
  )]

  if (!"VESSEL_UID" %in% names(Length)) {
    Length[, VESSEL_UID := paste0(
      SOURCE, "_V_",
      data.table::fifelse(is.na(VES_AKR_ADFG), as.character(HAUL_JOIN), as.character(VES_AKR_ADFG))
    )]
  }

  if (SEX) {
    Length <- Length[SEX %in% c("1", "2", "3"),
                     .(SUM_FREQUENCY = sum(SUM_FREQUENCY)),
                     by = .(YEAR, AREA2, GEAR, MONTH, CRUISE, VES_AKR_ADFG, VESSEL_UID,
                            HAUL_JOIN, HAUL_UID, SEX, LENGTH, YAGMH_STONS, YAGMH_SNUM)]
  } else {
    Length <- Length[, .(SUM_FREQUENCY = sum(SUM_FREQUENCY)),
                     by = .(YEAR, AREA2, GEAR, MONTH, CRUISE, VES_AKR_ADFG, VESSEL_UID,
                            HAUL_JOIN, HAUL_UID, LENGTH, YAGMH_STONS, YAGMH_SNUM)]
  }

  Length[, YAGMH_SFREQ := sum(SUM_FREQUENCY), by = .(HAUL_UID)]

  u_hauls <- unique(
    Length[, .(YEAR, AREA2, GEAR, MONTH, VESSEL_UID, HAUL_UID, YAGMH_STONS, YAGMH_SNUM, YAGMH_SFREQ)],
    by = "HAUL_UID"
  )
  L_YAGM <- u_hauls[, .(
    YAGM_STONS   = sum(YAGMH_STONS),
    YAGM_SNUM    = sum(YAGMH_SNUM),
    YAGM_SFREQ   = sum(YAGMH_SFREQ),
    YAGM_NHAUL   = data.table::uniqueN(HAUL_UID),
    YAGM_NVESSEL = data.table::uniqueN(VESSEL_UID)
  ), by = .(YEAR, AREA2, GEAR, MONTH)]

  Length <- merge(Length, L_YAGM, by = c("YEAR", "AREA2", "GEAR", "MONTH"), all.x = TRUE)
  y2 <- merge(Length, CATCHT4, by = c("YEAR", "AREA2", "GEAR", "MONTH"), all.x = TRUE)
  y2 <- y2[!is.na(YAGM_TNUM) & YAGM_TNUM > 0 & YAGM_SNUM > 0 & YAGMH_SFREQ > 0]

  y2[, `:=`(
    WEIGHT1 = SUM_FREQUENCY / YAGMH_SFREQ,
    WEIGHT2 = YAGMH_SNUM / YAGM_SNUM,
    WEIGHT3 = YAGM_TNUM / YG_TNUM,
    WEIGHT4 = YAGM_TNUM / Y_TNUM
  )]
  y2[, `:=`(
    WEIGHTX      = WEIGHT1 * WEIGHT2 * WEIGHT4,
    WEIGHTX_GEAR = WEIGHT1 * WEIGHT2 * WEIGHT3,
    STRATA       = paste(AREA2, MONTH, GEAR, sep = "_")
  )]

  min_lengths_num <- as.numeric(min_lengths)
  if (is.na(min_lengths_num) || min_lengths_num < 0) {
    stop("min_lengths must be a non-negative number.", call. = FALSE)
  }

  y_kept <- y2[YAGM_SFREQ >= min_lengths_num & WEIGHTX > 0]
  if (nrow(y_kept) == 0L) {
    stop("No strata met YAGM_SFREQ >= ", min_lengths_num, " with positive catch.", call. = FALSE)
  }

  # Target length bin vector (`1:max_len` when len_bins is NULL, else sorted unique len_bins)
  max_len <- as.integer(ceiling(max(y_kept$LENGTH)))
  target_bins <- if (is.null(len_bins)) {
    as.numeric(seq_len(max_len))
  } else {
    if (!is.numeric(len_bins) || length(len_bins) == 0L || any(is.na(len_bins))) {
      stop("len_bins must be NULL or a non-empty numeric vector.", call. = FALSE)
    }
    sort(unique(as.numeric(len_bins)))
  }

  # Preserve raw 1-cm catch-weighted length compositions for high-resolution ALK age projection
  if (!SEX) {
    lf1_raw1cm <- y_kept[, .(WEIGHT = sum(WEIGHTX)), by = .(YEAR, LENGTH)]
    lf1_raw1cm[, FREQ := WEIGHT / sum(WEIGHT), by = .(YEAR)]
    lf2_raw1cm <- y_kept[, .(WEIGHT_GEAR = sum(WEIGHTX_GEAR)), by = .(YEAR, GEAR, LENGTH)]
    lf2_raw1cm[, FREQ := WEIGHT_GEAR / sum(WEIGHT_GEAR), by = .(YEAR, GEAR)]
  } else {
    lf1_raw1cm <- y_kept[, .(WEIGHT = sum(WEIGHTX)), by = .(YEAR, SEX, LENGTH)]
    lf1_raw1cm[, FREQ := WEIGHT / sum(WEIGHT), by = .(YEAR)]
    lf2_raw1cm <- y_kept[, .(WEIGHT_GEAR = sum(WEIGHTX_GEAR)), by = .(YEAR, GEAR, SEX, LENGTH)]
    lf2_raw1cm[, FREQ := WEIGHT_GEAR / sum(WEIGHT_GEAR), by = .(YEAR, GEAR)]
  }

  y_kept[, LEN_BIN := if (is.null(len_bins)) as.numeric(LENGTH) else map_to_len_bins(LENGTH, target_bins)]
  years_present <- sort(unique(y_kept$YEAR))

  ## 3. Aggregate Catch-Weighted Length Compositions + Vectorized Sample Size Metrics
  if (!SEX) {
    y4 <- y_kept[, .(WEIGHT = sum(WEIGHTX)), by = .(YEAR, LENGTH = LEN_BIN)]
    y4[, FREQ := WEIGHT / sum(WEIGHT), by = .(YEAR)]

    grid1 <- data.table::CJ(YEAR = years_present, LENGTH = target_bins)
    y7 <- merge(grid1, y4[, .(YEAR, LENGTH, FREQ)], by = c("YEAR", "LENGTH"), all.x = TRUE)
    y7[is.na(FREQ), FREQ := 0]

    ess1 <- y_kept[, .(
      BootESS    = NA_real_,
      BootESS_VR = NA_real_,
      df         = NA_real_,
      NSAMP      = sum(SUM_FREQUENCY),
      NHAUL      = data.table::uniqueN(HAUL_UID),
      NVESSEL    = data.table::uniqueN(VESSEL_UID),
      NSTRATA    = data.table::uniqueN(STRATA)
    ), by = .(YEAR)]
    LF1 <- merge(y7, ess1, by = "YEAR", all.x = TRUE)
    data.table::setorder(LF1, YEAR, LENGTH)

    yg_pairs <- unique(y_kept[, .(YEAR, GEAR)])
    y4_g <- y_kept[, .(WEIGHT_GEAR = sum(WEIGHTX_GEAR)), by = .(YEAR, GEAR, LENGTH = LEN_BIN)]
    y4_g[, FREQ := WEIGHT_GEAR / sum(WEIGHT_GEAR), by = .(YEAR, GEAR)]

    grid2 <- yg_pairs[, .(LENGTH = target_bins), by = .(YEAR, GEAR)]
    y7_g <- merge(grid2, y4_g[, .(YEAR, GEAR, LENGTH, FREQ)], by = c("YEAR", "GEAR", "LENGTH"), all.x = TRUE)
    y7_g[is.na(FREQ), FREQ := 0]

    ess2 <- y_kept[, .(
      BootESS    = NA_real_,
      BootESS_VR = NA_real_,
      df         = NA_real_,
      NSAMP      = sum(SUM_FREQUENCY),
      NHAUL      = data.table::uniqueN(HAUL_UID),
      NVESSEL    = data.table::uniqueN(VESSEL_UID),
      NSTRATA    = data.table::uniqueN(STRATA)
    ), by = .(YEAR, GEAR)]
    LF1.1 <- merge(y7_g, ess2, by = c("YEAR", "GEAR"), all.x = TRUE)
    LF1.1 <- LF1.1[NSAMP > 0]
    data.table::setorder(LF1.1, YEAR, GEAR, LENGTH)
  } else {
    sexs <- c("1", "2", "3")

    y4 <- y_kept[, .(WEIGHT = sum(WEIGHTX)), by = .(YEAR, SEX, LENGTH = LEN_BIN)]
    y4[, FREQ := WEIGHT / sum(WEIGHT), by = .(YEAR)]

    grid1 <- data.table::CJ(YEAR = years_present, SEX = sexs, LENGTH = target_bins)
    y7 <- merge(grid1, y4[, .(YEAR, SEX, LENGTH, FREQ)], by = c("YEAR", "SEX", "LENGTH"), all.x = TRUE)
    y7[is.na(FREQ), FREQ := 0]

    ess_raw1 <- y_kept[, .(
      NSAMP   = sum(SUM_FREQUENCY),
      NHAUL   = data.table::uniqueN(HAUL_UID),
      NVESSEL = data.table::uniqueN(VESSEL_UID),
      NSTRATA = data.table::uniqueN(STRATA)
    ), by = .(YEAR, SEX)]
    ess_grid1 <- data.table::CJ(YEAR = years_present, SEX = sexs)
    ess1 <- merge(ess_grid1, ess_raw1, by = c("YEAR", "SEX"), all.x = TRUE)
    ess1[, `:=`(
      BootESS    = NA_real_,
      BootESS_VR = NA_real_,
      df         = NA_real_,
      NSAMP      = data.table::fifelse(is.na(NSAMP), 0, as.numeric(NSAMP)),
      NHAUL      = data.table::fifelse(is.na(NHAUL), 0L, NHAUL),
      NVESSEL    = data.table::fifelse(is.na(NVESSEL), 0L, NVESSEL),
      NSTRATA    = data.table::fifelse(is.na(NSTRATA), 0L, NSTRATA)
    )]
    data.table::setcolorder(ess1, c("YEAR", "SEX", "BootESS", "BootESS_VR", "df", "NSAMP", "NHAUL", "NVESSEL", "NSTRATA"))
    LF1 <- merge(y7, ess1, by = c("YEAR", "SEX"), all.x = TRUE)
    data.table::setorder(LF1, YEAR, SEX, LENGTH)

    yg_pairs <- unique(y_kept[, .(YEAR, GEAR)])
    y4_g <- y_kept[, .(WEIGHT_GEAR = sum(WEIGHTX_GEAR)), by = .(YEAR, GEAR, SEX, LENGTH = LEN_BIN)]
    y4_g[, FREQ := WEIGHT_GEAR / sum(WEIGHT_GEAR), by = .(YEAR, GEAR)]

    grid2 <- yg_pairs[, data.table::CJ(SEX = sexs, LENGTH = target_bins), by = .(YEAR, GEAR)]
    y7_g <- merge(grid2, y4_g[, .(YEAR, GEAR, SEX, LENGTH, FREQ)],
                  by = c("YEAR", "GEAR", "SEX", "LENGTH"), all.x = TRUE)
    y7_g[is.na(FREQ), FREQ := 0]

    ess_raw2 <- y_kept[, .(
      NSAMP   = sum(SUM_FREQUENCY),
      NHAUL   = data.table::uniqueN(HAUL_UID),
      NVESSEL = data.table::uniqueN(VESSEL_UID),
      NSTRATA = data.table::uniqueN(STRATA)
    ), by = .(YEAR, GEAR, SEX)]
    ess_grid2 <- yg_pairs[, .(SEX = sexs), by = .(YEAR, GEAR)]
    ess2 <- merge(ess_grid2, ess_raw2, by = c("YEAR", "GEAR", "SEX"), all.x = TRUE)
    ess2[, `:=`(
      BootESS    = NA_real_,
      BootESS_VR = NA_real_,
      df         = NA_real_,
      NSAMP      = data.table::fifelse(is.na(NSAMP), 0, as.numeric(NSAMP)),
      NHAUL      = data.table::fifelse(is.na(NHAUL), 0L, NHAUL),
      NVESSEL    = data.table::fifelse(is.na(NVESSEL), 0L, NVESSEL),
      NSTRATA    = data.table::fifelse(is.na(NSTRATA), 0L, NSTRATA)
    )]
    data.table::setcolorder(ess2, c("YEAR", "SEX", "GEAR", "BootESS", "BootESS_VR", "df", "NSAMP", "NHAUL", "NVESSEL", "NSTRATA"))
    LF1.1 <- merge(y7_g, ess2, by = c("YEAR", "SEX", "GEAR"), all.x = TRUE)
    LF1.1 <- LF1.1[NSAMP > 0]
    data.table::setorder(LF1.1, YEAR, GEAR, SEX, LENGTH)
  }

  kept_strata <- unique(y_kept[, .(YEAR, GEAR, AREA2, MONTH, YAGM_NHAUL, YAGM_NVESSEL)])
  catch_cov <- merge(
    CATCHT4,
    kept_strata[, COVERED := TRUE],
    by = c("YEAR", "GEAR", "AREA2", "MONTH"),
    all.x = TRUE
  )
  catch_cov_summary <- catch_cov[, .(
    TOTAL_CATCH_TONS   = sum(YAGM_TONS),
    COVERED_CATCH_PROP = sum(YAGM_TNUM[!is.na(COVERED)]) / sum(YAGM_TNUM),
    N_STRATA_KEPT      = sum(!is.na(COVERED)),
    N_STRATA_H1        = sum(!is.na(COVERED) & YAGM_NHAUL == 1L),
    N_STRATA_V1        = sum(!is.na(COVERED) & YAGM_NVESSEL == 1L),
    CATCH_PROP_IN_H1   = sum(YAGM_TNUM[!is.na(COVERED) & YAGM_NHAUL == 1L]) / sum(YAGM_TNUM),
    CATCH_PROP_IN_V1   = sum(YAGM_TNUM[!is.na(COVERED) & YAGM_NVESSEL == 1L]) / sum(YAGM_TNUM)
  ), by = .(YEAR)]

  ## 4. Optional Catch-Weighted Fishery Age Composition via Hierarchical ALK
  ages <- NULL
  AF1 <- NULL
  AF1.1 <- NULL
  if (AGE) {
    if (is.null(age_dt) || nrow(age_dt) == 0L) {
      warning("AGE = TRUE requested, but no observer age records were found.", call. = FALSE)
      AF1 <- data.table::data.table()
      AF1.1 <- data.table::data.table()
    } else {
      ages <- prepare_age_records(age_dt, min_age = min_age, max_age = max_age, valid_gears = valid_gears)
      age_res <- project_alk_age_compositions(
        LF1                 = lf1_raw1cm,
        LF1.1               = lf2_raw1cm,
        ages                = ages,
        SEX                 = SEX,
        min_age             = min_age,
        max_age             = max_age,
        alk_by_gear         = alk_by_gear,
        alk_bin_fallback_cm = alk_bin_fallback_cm
      )
      AF1   <- age_res$age_single[, `:=`(BootESS = NA_real_, BootESS_VR = NA_real_)]
      AF1.1 <- age_res$age_by_gear[, `:=`(BootESS = NA_real_, BootESS_VR = NA_real_)]
    }
  }

  ## 5. Optional 3-Stage Hierarchical Bootstrap for Effective Sample Size (`BootESS`)
  deff_table <- NULL
  if (isTRUE(boot_ess) && as.integer(boot_n) >= 2L) {
    boot_out <- run_three_stage_bootstrap(
      y_kept              = y_kept,
      CATCHT4             = CATCHT4,
      LF1                 = LF1,
      LF1.1               = LF1.1,
      target_bins         = target_bins,
      SEX                 = SEX,
      AGE                 = AGE,
      ages                = ages,
      AF1                 = AF1,
      AF1.1               = AF1.1,
      min_age             = min_age,
      max_age             = max_age,
      alk_by_gear         = alk_by_gear,
      alk_bin_fallback_cm = alk_bin_fallback_cm,
      boot_n              = boot_n,
      boot_seed           = boot_seed,
      default_deff        = default_deff
    )
    LF1        <- boot_out$LF1
    LF1.1      <- boot_out$LF1.1
    AF1        <- boot_out$AF1
    AF1.1      <- boot_out$AF1.1
    deff_table <- boot_out$deff_table
  }

  if (!AGE) {
    out <- list(LF1, LF1.1)
    attr(out, "catch_coverage") <- catch_cov_summary
    attr(out, "borrowed_deff")  <- deff_table
    return(out)
  }

  list(
    length_single  = LF1,
    length_by_gear = LF1.1,
    age_single     = AF1,
    age_by_gear    = AF1.1,
    catch_coverage = catch_cov_summary,
    borrowed_deff  = deff_table
  )
}

#' @noRd
prepare_age_records <- function(age_dt, min_age = 0L, max_age = 20L, valid_gears = c("POT", "TRW", "HAL")) {
  ages <- data.table::as.data.table(data.table::copy(age_dt))
  data.table::setnames(ages, toupper(names(ages)))

  ages <- ages[!is.na(AGE) & !is.na(LENGTH) & LENGTH > 0 & GEAR %in% valid_gears]
  ages[, `:=`(
    YEAR   = as.integer(YEAR),
    LENGTH = as.numeric(LENGTH),
    AGE    = as.integer(AGE),
    SEX    = toupper(trimws(as.character(SEX)))
  )]

  ages[SEX == "F", SEX := "1"]
  ages[SEX == "M", SEX := "2"]
  ages[!SEX %in% c("1", "2"), SEX := "3"]

  ages <- ages[AGE >= min_age]
  ages[, AGE_BIN := pmin(AGE, as.integer(max_age))]
  if (!"SOURCE" %in% names(ages)) ages[, SOURCE := "OBS"]

  if ("CRUISE" %in% names(ages)) {
    ages[, HAUL_UID := paste0(SOURCE, "_", CRUISE, "_", HAUL_JOIN)]
  } else {
    ages[, HAUL_UID := paste0(SOURCE, "_", HAUL_JOIN)]
  }

  if ("VESSEL" %in% names(ages)) {
    ages[, VESSEL_UID := paste0(
      SOURCE, "_V_",
      data.table::fifelse(!is.na(VESSEL) & nzchar(as.character(VESSEL)), as.character(VESSEL), as.character(HAUL_JOIN))
    )]
  } else {
    ages[, VESSEL_UID := HAUL_UID]
  }
  ages
}

#' @noRd
project_alk_age_compositions <- function(
  LF1,
  LF1.1,
  ages,
  SEX,
  min_age,
  max_age,
  alk_by_gear = TRUE,
  alk_bin_fallback_cm = 5L
) {
  age_vec <- seq.int(as.integer(min_age), as.integer(max_age))
  bw <- max(1L, as.integer(alk_bin_fallback_cm))
  ages <- data.table::copy(ages)
  ages[, L_COARSE := floor(LENGTH / bw) * bw]

  make_alk <- function(dt, by_cols) {
    cnt <- dt[, .(N_AGE = .N), by = c(by_cols, "AGE_BIN")]
    cnt[, P_AGE := N_AGE / sum(N_AGE), by = by_cols]
    cnt[, N_AGE := NULL]
    cnt
  }

  alk_y_len    <- make_alk(ages, c("YEAR", "LENGTH"))
  alk_y_coarse <- make_alk(ages, c("YEAR", "L_COARSE"))
  alk_ys_len   <- make_alk(ages[SEX %in% c("1", "2")], c("YEAR", "SEX", "LENGTH"))
  alk_yg_len   <- make_alk(ages, c("YEAR", "GEAR", "LENGTH"))
  alk_ygs_len  <- make_alk(ages[SEX %in% c("1", "2")], c("YEAR", "GEAR", "SEX", "LENGTH"))

  aged_years <- sort(unique(ages$YEAR))

  ## --- A. Single-Fleet Catch-at-Age ---
  lf_s <- data.table::copy(LF1[YEAR %in% aged_years & FREQ > 0])
  lf_s[, `:=`(CELL_ID = .I, L_COARSE = floor(LENGTH / bw) * bw)]

  if (!SEX) {
    matched_exact <- merge(lf_s, alk_y_len, by = c("YEAR", "LENGTH"), allow.cartesian = TRUE)
    matched_exact[, EXACT_ALK := TRUE]
    unmatched <- lf_s[!CELL_ID %in% unique(matched_exact$CELL_ID)]
    matched_fb <- merge(unmatched, alk_y_coarse, by = c("YEAR", "L_COARSE"), allow.cartesian = TRUE)
    matched_fb[, EXACT_ALK := FALSE]
    proj_s <- data.table::rbindlist(list(matched_exact, matched_fb), use.names = TRUE, fill = TRUE)

    af_raw <- proj_s[, .(WEIGHT_AGE = sum(FREQ * P_AGE)), by = .(YEAR, AGE = AGE_BIN)]
    af_raw[, FREQ := WEIGHT_AGE / sum(WEIGHT_AGE), by = .(YEAR)]

    cov_s <- proj_s[, .(ALK_EXACT_COV = sum(FREQ[EXACT_ALK] * P_AGE[EXACT_ALK])), by = .(YEAR)]
    samp_s <- ages[, .(
      NSAMP_AGE   = .N,
      NHAUL_AGE   = data.table::uniqueN(HAUL_UID),
      NVESSEL_AGE = data.table::uniqueN(VESSEL_UID)
    ), by = .(YEAR)]

    grid_s <- data.table::CJ(YEAR = sort(unique(af_raw$YEAR)), AGE = age_vec)
    AF1 <- merge(grid_s, af_raw[, .(YEAR, AGE, FREQ)], by = c("YEAR", "AGE"), all.x = TRUE)
    AF1[is.na(FREQ), FREQ := 0]
    AF1 <- merge(AF1, samp_s, by = "YEAR", all.x = TRUE)
    AF1 <- merge(AF1, cov_s, by = "YEAR", all.x = TRUE)
    data.table::setorder(AF1, YEAR, AGE)
  } else {
    sexs <- c("1", "2", "3")
    m1 <- merge(lf_s, alk_ys_len, by = c("YEAR", "SEX", "LENGTH"), allow.cartesian = TRUE)
    m1[, EXACT_ALK := TRUE]
    rem1 <- lf_s[!CELL_ID %in% unique(m1$CELL_ID)]
    m2 <- merge(rem1, alk_y_len, by = c("YEAR", "LENGTH"), allow.cartesian = TRUE)
    m2[, EXACT_ALK := TRUE]
    rem2 <- rem1[!CELL_ID %in% unique(m2$CELL_ID)]
    m3 <- merge(rem2, alk_y_coarse, by = c("YEAR", "L_COARSE"), allow.cartesian = TRUE)
    m3[, EXACT_ALK := FALSE]
    proj_s <- data.table::rbindlist(list(m1, m2, m3), use.names = TRUE, fill = TRUE)

    af_raw <- proj_s[, .(WEIGHT_AGE = sum(FREQ * P_AGE)), by = .(YEAR, SEX, AGE = AGE_BIN)]
    af_raw[, FREQ := WEIGHT_AGE / sum(WEIGHT_AGE), by = .(YEAR)]

    samp_s <- ages[, .(
      NSAMP_AGE   = .N,
      NHAUL_AGE   = data.table::uniqueN(HAUL_UID),
      NVESSEL_AGE = data.table::uniqueN(VESSEL_UID)
    ), by = .(YEAR, SEX)]
    af_years <- sort(unique(af_raw$YEAR))
    grid_s <- data.table::CJ(YEAR = af_years, SEX = sexs, AGE = age_vec)
    AF1 <- merge(grid_s, af_raw[, .(YEAR, SEX, AGE, FREQ)], by = c("YEAR", "SEX", "AGE"), all.x = TRUE)
    AF1[is.na(FREQ), FREQ := 0]
    AF1 <- merge(AF1, samp_s, by = c("YEAR", "SEX"), all.x = TRUE)
    AF1[is.na(NSAMP_AGE), `:=`(NSAMP_AGE = 0L, NHAUL_AGE = 0L, NVESSEL_AGE = 0L)]
    data.table::setorder(AF1, YEAR, SEX, AGE)
  }

  ## --- B. Multi-Gear Catch-at-Age ---
  lf_g <- data.table::copy(LF1.1[YEAR %in% aged_years & FREQ > 0])
  lf_g[, `:=`(CELL_ID = .I, L_COARSE = floor(LENGTH / bw) * bw)]

  if (!SEX) {
    if (alk_by_gear) {
      g1 <- merge(lf_g, alk_yg_len, by = c("YEAR", "GEAR", "LENGTH"), allow.cartesian = TRUE)
      g1[, EXACT_ALK := TRUE]
      grem1 <- lf_g[!CELL_ID %in% unique(g1$CELL_ID)]
    } else {
      g1 <- data.table::data.table()
      grem1 <- lf_g
    }
    g2 <- merge(grem1, alk_y_len, by = c("YEAR", "LENGTH"), allow.cartesian = TRUE)
    g2[, EXACT_ALK := !alk_by_gear]
    grem2 <- grem1[!CELL_ID %in% unique(g2$CELL_ID)]
    g3 <- merge(grem2, alk_y_coarse, by = c("YEAR", "L_COARSE"), allow.cartesian = TRUE)
    g3[, EXACT_ALK := FALSE]
    proj_g <- data.table::rbindlist(list(g1, g2, g3), use.names = TRUE, fill = TRUE)

    af_g_raw <- proj_g[, .(WEIGHT_AGE = sum(FREQ * P_AGE)), by = .(YEAR, GEAR, AGE = AGE_BIN)]
    af_g_raw[, FREQ := WEIGHT_AGE / sum(WEIGHT_AGE), by = .(YEAR, GEAR)]

    samp_g <- ages[, .(
      NSAMP_AGE   = .N,
      NHAUL_AGE   = data.table::uniqueN(HAUL_UID),
      NVESSEL_AGE = data.table::uniqueN(VESSEL_UID)
    ), by = .(YEAR, GEAR)]
    yg_aged <- unique(af_g_raw[, .(YEAR, GEAR)])
    grid_g <- yg_aged[, .(AGE = age_vec), by = .(YEAR, GEAR)]
    AF1.1 <- merge(grid_g, af_g_raw[, .(YEAR, GEAR, AGE, FREQ)], by = c("YEAR", "GEAR", "AGE"), all.x = TRUE)
    AF1.1[is.na(FREQ), FREQ := 0]
    AF1.1 <- merge(AF1.1, samp_g, by = c("YEAR", "GEAR"), all.x = TRUE)
    AF1.1[is.na(NSAMP_AGE), `:=`(NSAMP_AGE = 0L, NHAUL_AGE = 0L, NVESSEL_AGE = 0L)]
    data.table::setorder(AF1.1, YEAR, GEAR, AGE)
  } else {
    sexs <- c("1", "2", "3")
    if (alk_by_gear) {
      g1 <- merge(lf_g, alk_ygs_len, by = c("YEAR", "GEAR", "SEX", "LENGTH"), allow.cartesian = TRUE)
      grem1 <- lf_g[!CELL_ID %in% unique(g1$CELL_ID)]
      g2 <- merge(grem1, alk_yg_len, by = c("YEAR", "GEAR", "LENGTH"), allow.cartesian = TRUE)
      grem2 <- grem1[!CELL_ID %in% unique(g2$CELL_ID)]
    } else {
      g1 <- data.table::data.table()
      g2 <- data.table::data.table()
      grem2 <- lf_g
    }
    g3 <- merge(grem2, alk_ys_len, by = c("YEAR", "SEX", "LENGTH"), allow.cartesian = TRUE)
    grem3 <- grem2[!CELL_ID %in% unique(g3$CELL_ID)]
    g4 <- merge(grem3, alk_y_len, by = c("YEAR", "LENGTH"), allow.cartesian = TRUE)
    grem4 <- grem3[!CELL_ID %in% unique(g4$CELL_ID)]
    g5 <- merge(grem4, alk_y_coarse, by = c("YEAR", "L_COARSE"), allow.cartesian = TRUE)
    proj_g <- data.table::rbindlist(list(g1, g2, g3, g4, g5), use.names = TRUE, fill = TRUE)

    af_g_raw <- proj_g[, .(WEIGHT_AGE = sum(FREQ * P_AGE)), by = .(YEAR, GEAR, SEX, AGE = AGE_BIN)]
    af_g_raw[, FREQ := WEIGHT_AGE / sum(WEIGHT_AGE), by = .(YEAR, GEAR)]

    samp_g <- ages[, .(
      NSAMP_AGE   = .N,
      NHAUL_AGE   = data.table::uniqueN(HAUL_UID),
      NVESSEL_AGE = data.table::uniqueN(VESSEL_UID)
    ), by = .(YEAR, GEAR, SEX)]
    yg_aged <- unique(af_g_raw[, .(YEAR, GEAR)])
    grid_g <- yg_aged[, data.table::CJ(SEX = sexs, AGE = age_vec), by = .(YEAR, GEAR)]
    AF1.1 <- merge(grid_g, af_g_raw[, .(YEAR, GEAR, SEX, AGE, FREQ)],
                   by = c("YEAR", "GEAR", "SEX", "AGE"), all.x = TRUE)
    AF1.1[is.na(FREQ), FREQ := 0]
    AF1.1 <- merge(AF1.1, samp_g, by = c("YEAR", "GEAR", "SEX"), all.x = TRUE)
    AF1.1[is.na(NSAMP_AGE), `:=`(NSAMP_AGE = 0L, NHAUL_AGE = 0L, NVESSEL_AGE = 0L)]
    data.table::setorder(AF1.1, YEAR, GEAR, SEX, AGE)
  }

  list(age_single = AF1, age_by_gear = AF1.1)
}

#' Pull and Compute Catch-Weighted Fishery Length and Age Compositions
#'
#' Queries AFSC (`NORPAC` / `OBSINT`) and AKFIN (`COUNCIL`) Oracle databases to
#' construct catch-representative domestic + foreign fishery length compositions,
#' optional hierarchical Age-Length Key (ALK) marginal age compositions, and
#' 3-stage hierarchical bootstrap Input Sample Sizes (`BootESS`) for single-fleet
#' and multi-gear (`TRW`, `HAL`, `POT`) Stock Synthesis assessment models.
#'
#' @param species Numeric or character observer species code(s) (e.g., `202` for
#'   Pacific cod). If `NULL`, looks up `fsh_sp_str` in the calling environment.
#' @param species_catch Character AKFIN Catch Accounting species group code
#'   (e.g., `"PCOD"`). If `NULL`, looks up `fsh_sp_label` in the calling environment.
#' @param for_species_catch Character Foreign Blend species name (e.g.,
#'   `"PACIFIC COD"`). If `NULL`, looks up `for_sp_label` in the calling environment.
#' @param sp_area Character FMP subarea: `"BS"`, `"AI"`, or `"GOA"`. If `NULL`,
#'   looks up `fsh_sp_area` in the calling environment.
#' @param ly Integer terminal assessment year (`YEAR <= ly`). If `NULL`, looks up
#'   `final_year` in the calling environment.
#' @param PORT Logical; if `TRUE` (default), combines at-sea and shoreside port
#'   observer data across Eras A--D; if `FALSE`, restricts both length and age
#'   data to at-sea hauls.
#' @inheritParams compute_catch_compositions
#' @param afsc_con Active `DBIConnection` to the AFSC Oracle database (e.g., from
#'   [fma_connect_afsc()]). If `NULL`, looks up `afsc` in the calling environment.
#' @param akfin_con Active `DBIConnection` to the AKFIN Oracle database (e.g., from
#'   [fma_connect_akfin()]). If `NULL`, looks up `akfin` in the calling environment.
#' @param sql_dir Optional directory path overriding bundled `inst/sql/` queries.
#'
#' @inherit compute_catch_compositions return references
#' @export
#' @examples
#' \dontrun{
#' Sys.setenv(FMA_DATA_MODE = "confidential")
#' afsc  <- fma_connect_afsc()
#' akfin <- fma_connect_akfin()
#'
#' comp <- FMA_ISS(
#'   species           = 202,
#'   species_catch     = "PCOD",
#'   for_species_catch = "PACIFIC COD",
#'   sp_area           = "BS",
#'   ly                = 2024,
#'   SEX               = FALSE,
#'   PORT              = TRUE,
#'   min_lengths       = 10L,
#'   len_bins          = seq(0.5, 119.5, 1),
#'   AGE               = TRUE,
#'   min_age           = 0L,
#'   max_age           = 20L,
#'   boot_ess          = TRUE,
#'   boot_n            = 500L,
#'   boot_seed         = 2024L,
#'   afsc_con          = afsc,
#'   akfin_con         = akfin
#' )
#' DBI::dbDisconnect(afsc)
#' DBI::dbDisconnect(akfin)
#' }
FMA_ISS <- function(
  species           = NULL,
  species_catch     = NULL,
  for_species_catch = NULL,
  sp_area           = NULL,
  ly                = NULL,
  SEX               = TRUE,
  PORT              = TRUE,
  min_lengths       = 30L,
  len_bins          = NULL,
  AGE               = FALSE,
  min_age           = 0L,
  max_age           = 20L,
  alk_by_gear       = TRUE,
  boot_ess          = TRUE,
  boot_n            = 500L,
  boot_seed         = NULL,
  default_deff      = 3.0,
  afsc_con          = NULL,
  akfin_con         = NULL,
  sql_dir           = NULL
) {
  caller_env <- parent.frame()
  if (is.null(species))           species           <- get0("fsh_sp_str",   envir = caller_env)
  if (is.null(species_catch))     species_catch     <- get0("fsh_sp_label", envir = caller_env)
  if (is.null(for_species_catch)) for_species_catch <- get0("for_sp_label", envir = caller_env)
  if (is.null(sp_area))           sp_area           <- get0("fsh_sp_area",  envir = caller_env)
  if (is.null(ly))                ly                <- get0("final_year",   envir = caller_env)
  if (is.null(afsc_con))          afsc_con          <- get0("afsc",         envir = caller_env)
  if (is.null(akfin_con))         akfin_con         <- get0("akfin",        envir = caller_env)

  if (is.null(species) || is.null(species_catch) || is.null(for_species_catch) ||
      is.null(sp_area) || is.null(ly)) {
    stop(
      "Missing required fishery identifiers (`species`, `species_catch`, ",
      "`for_species_catch`, `sp_area`, `ly`).",
      call. = FALSE
    )
  }
  if (is.null(afsc_con) || is.null(akfin_con)) {
    stop(
      "Active DBI connections `afsc_con` and `akfin_con` are required ",
      "(e.g., via fma_connect_afsc() and fma_connect_akfin()).",
      call. = FALSE
    )
  }

  region <- switch(
    sp_area,
    "AI"  = "BETWEEN 540 AND 544",
    "GOA" = "BETWEEN 600 AND 699",
    "BS"  = "BETWEEN 500 AND 539",
    stop("Unsupported sp_area '", sp_area, "'. Expected 'BS', 'GOA', or 'AI'.", call. = FALSE)
  )

  run_dt <- function(con, lines) {
    dt <- data.table::as.data.table(sql_run(con, lines))
    data.table::setnames(dt, toupper(names(dt)))
    dt
  }

  ## 1. At-sea Domestic + Foreign Observer Length & Species Composition
  lfreq <- readLines(resolve_sql_path("dom_length.sql", sql_dir))
  lfreq <- sql_filter(sql_precode = "IN", x = species, sql_code = lfreq, flag = "-- insert species")
  lfreq <- sql_add(x = region, sql_code = lfreq, flag = "-- insert region")
  Dspcomp <- run_dt(akfin_con, lfreq)[EXTRAPOLATED_WEIGHT > 0 & NUMB > 0]
  Dspcomp[, `:=`(SOURCE = "DOMESTIC", YEAR = as.integer(YEAR), MONTH = as.integer(MONTH))]

  Flfreq <- readLines(resolve_sql_path("for_length.sql", sql_dir))
  Flfreq <- sql_filter(sql_precode = "IN", x = species, sql_code = Flfreq, flag = "-- insert species")
  Flfreq <- sql_add(x = region, sql_code = Flfreq, flag = "-- insert region")
  Fspcomp <- run_dt(afsc_con, Flfreq)[EXTRAPOLATED_WEIGHT > 0 & NUMB > 0]
  Fspcomp[, `:=`(SOURCE = "FOREIGN", YEAR = as.integer(YEAR), MONTH = as.integer(MONTH))]

  Tspcomp <- data.table::rbindlist(list(Fspcomp, Dspcomp), use.names = TRUE, fill = TRUE)
  Tspcomp <- Tspcomp[YEAR <= as.integer(ly)]
  Tspcomp[, `:=`(
    AREA    = as.numeric(AREA),
    QUARTER = (MONTH - 1L) %/% 3L + 1L
  )]
  Tspcomp[, AREA2 := trunc(AREA / 10) * 10]
  Tspcomp[AREA2 == 500, AREA2 := 510]
  Tspcomp[, VESSEL_UID := paste0(
    SOURCE, "_V_",
    data.table::fifelse(!is.na(VES_AKR_ADFG) & nzchar(as.character(VES_AKR_ADFG)),
                        as.character(VES_AKR_ADFG),
                        as.character(PERMIT))
  )]

  std_cols <- c("SPECIES", "YEAR", "GEAR", "AREA2", "AREA", "MONTH", "QUARTER",
                "CRUISE", "VES_AKR_ADFG", "VESSEL_UID", "HAUL_JOIN", "SEX", "LENGTH",
                "SUM_FREQUENCY", "EXTRAPOLATED_WEIGHT", "NUMB", "SOURCE")
  OBS_DATA <- Tspcomp[, std_cols, with = FALSE]

  avwt_tables <- build_avewt_hierarchy(Tspcomp)

  ## 2. Port Observer Length Data across the 4 Historical Reporting Eras
  if (PORT) {
    # Era A (1990-1998): Port species comp available directly
    PAlfreq <- readLines(resolve_sql_path("dom_length_port_A.sql", sql_dir))
    PAlfreq <- sql_filter(sql_precode = "IN", x = species, sql_code = PAlfreq, flag = "-- insert species")
    PAlfreq <- sql_add(x = region, sql_code = PAlfreq, flag = "-- insert region")
    PAD <- run_dt(afsc_con, PAlfreq)[!is.na(EXTRAPOLATED_WEIGHT) & EXTRAPOLATED_WEIGHT > 0 & !is.na(GEAR)]
    PAD[, `:=`(YEAR = as.integer(YEAR), MONTH = as.integer(MONTH), AREA = as.numeric(AREA))]
    PAD <- PAD[YEAR <= 1998L & YEAR <= as.integer(ly)]
    PAD[, `:=`(QUARTER = (MONTH - 1L) %/% 3L + 1L, AREA2 = trunc(AREA / 10) * 10)]
    PAD[AREA2 == 500, AREA2 := 510]
    assign_avewt_inplace(PAD, avwt_tables)
    PAD[, `:=`(
      NUMB       = EXTRAPOLATED_WEIGHT / AVEWT,
      SOURCE     = "PORT_A",
      VESSEL_UID = paste0("PORT_A_V_", data.table::fifelse(!is.na(VES_AKR_ADFG), as.character(VES_AKR_ADFG), as.character(PERMIT)))
    )]
    PORTAL <- PAD[, std_cols, with = FALSE]

    # Pull Fish Tickets once for Era B (1999-2007) and Era D (2008-2010), collapsed to 1 row per ticket
    PBftckt <- readLines(resolve_sql_path("fish_ticket.sql", sql_dir))
    PBftckt <- sql_filter(sql_precode = "IN", x = species_catch, sql_code = PBftckt, flag = "-- insert species")
    FT_RAW <- run_dt(akfin_con, PBftckt)
    FT_RAW[, `:=`(
      DELIVERING_VESSEL = as.numeric(DELIVERING_VESSEL),
      DELIVERY_DATE     = as.character(as.Date(as.character(DELIVERY_DATE), format = "%Y%m%d"))
    )]
    FT_BY_TICKET <- FT_RAW[, .(
      TONS_LANDED       = sum(TONS, na.rm = TRUE),
      DELIVERY_DATE     = DELIVERY_DATE[[1L]],
      DELIVERING_VESSEL = DELIVERING_VESSEL[[1L]]
    ), by = .(FISH_TICKET_NO)]
    FT_BY_VES_DATE <- FT_RAW[!is.na(DELIVERING_VESSEL) & !is.na(DELIVERY_DATE), .(
      TONS_LANDED = sum(TONS, na.rm = TRUE)
    ), by = .(DELIVERING_VESSEL, DELIVERY_DATE)]

    # Era B (1999-2007): Fish ticket number match + 7-day rolling fallback
    PBlfreq <- readLines(resolve_sql_path("dom_length_port_B.sql", sql_dir))
    PBlfreq <- sql_filter(sql_precode = "IN", x = species, sql_code = PBlfreq, flag = "-- insert species")
    PBlfreq <- sql_add(x = region, sql_code = PBlfreq, flag = "-- insert region")
    PBL <- run_dt(afsc_con, PBlfreq)
    PBL[, `:=`(
      YEAR              = as.integer(YEAR),
      AREA              = as.numeric(AREA),
      DELIVERING_VESSEL = as.numeric(DELIVERING_VESSEL),
      DELIVERY_DATE     = as.character(as.Date(DELIVERY_DATE))
    )]
    PBL <- PBL[YEAR >= 1999L & YEAR <= 2007L & YEAR <= as.integer(ly)]
    PBL[FT_BY_TICKET, on = "FISH_TICKET_NO", TONS_LANDED := i.TONS_LANDED]

    pbl_exact <- PBL[!is.na(TONS_LANDED)]
    pbl_miss  <- PBL[is.na(TONS_LANDED)][, TONS_LANDED := NULL]
    if (nrow(pbl_miss) > 0L) {
      pbl_fuzzy <- fuzzy_dates_dt(pbl_miss, FT_BY_VES_DATE, ndays = 7L)[!is.na(TONS_LANDED)]
      pbl_fuzzy[, date_diff := NULL]
      PBCOMB <- data.table::rbindlist(list(pbl_exact, pbl_fuzzy), use.names = TRUE, fill = TRUE)
    } else {
      PBCOMB <- pbl_exact
    }
    PBCOMB[, `:=`(
      MONTH   = as.integer(lubridate::month(as.Date(DELIVERY_DATE))),
      AREA2   = trunc(AREA / 10) * 10
    )]
    PBCOMB[, QUARTER := (MONTH - 1L) %/% 3L + 1L]
    PBCOMB[AREA2 == 500, AREA2 := 510]
    assign_avewt_inplace(PBCOMB, avwt_tables)
    PBCOMB[, `:=`(
      EXTRAPOLATED_WEIGHT = TONS_LANDED * 1000,
      NUMB                = (TONS_LANDED * 1000) / AVEWT,
      VES_AKR_ADFG        = DELIVERING_VESSEL,
      SOURCE              = "PORT_B",
      VESSEL_UID          = paste0("PORT_B_V_", data.table::fifelse(!is.na(DELIVERING_VESSEL), as.character(DELIVERING_VESSEL), as.character(VESSEL)))
    )]
    PORTBL <- PBCOMB[, std_cols, with = FALSE]

    # Era D (2008-2010): 7-day rolling vessel-date match
    PDlfreq <- readLines(resolve_sql_path("dom_length_port_D.sql", sql_dir))
    PDlfreq <- sql_filter(sql_precode = "IN", x = species, sql_code = PDlfreq, flag = "-- insert species")
    PDlfreq <- sql_add(x = region, sql_code = PDlfreq, flag = "-- insert region")
    PDL <- run_dt(afsc_con, PDlfreq)
    PDL[, `:=`(
      YEAR              = as.integer(YEAR),
      AREA              = as.numeric(AREA),
      DELIVERING_VESSEL = as.numeric(DELIVERING_VESSEL),
      DELIVERY_DATE     = as.character(as.Date(DELIVERY_DATE))
    )]
    PDL <- PDL[YEAR >= 2008L & YEAR <= 2010L & YEAR <= as.integer(ly)]
    PDCOMB <- fuzzy_dates_dt(PDL, FT_BY_VES_DATE, ndays = 7L)[!is.na(TONS_LANDED)]
    PDCOMB[, `:=`(
      MONTH = as.integer(lubridate::month(as.Date(DELIVERY_DATE))),
      AREA2 = trunc(AREA / 10) * 10
    )]
    PDCOMB[, QUARTER := (MONTH - 1L) %/% 3L + 1L]
    PDCOMB[AREA2 == 500, AREA2 := 510]
    assign_avewt_inplace(PDCOMB, avwt_tables)
    PDCOMB[, `:=`(
      EXTRAPOLATED_WEIGHT = TONS_LANDED * 1000,
      NUMB                = (TONS_LANDED * 1000) / AVEWT,
      VES_AKR_ADFG        = DELIVERING_VESSEL,
      SOURCE              = "PORT_D",
      VESSEL_UID          = paste0("PORT_D_V_", data.table::fifelse(!is.na(DELIVERING_VESSEL), as.character(DELIVERING_VESSEL), as.character(PERMIT)))
    )]
    PORTDL <- PDCOMB[, std_cols, with = FALSE]

    # Era C (2011-present): Linked via LANDING_REPORT_ID, using true delivering `VESSEL`
    PClfreq <- readLines(resolve_sql_path("dom_length_port_C.sql", sql_dir))
    PClfreq <- sql_filter(sql_precode = "IN", x = species, sql_code = PClfreq, flag = "-- insert species")
    PClfreq <- sql_filter(sql_precode = "IN", x = species_catch, sql_code = PClfreq, flag = "-- insert catch_species")
    PClfreq <- sql_add(x = region, sql_code = PClfreq, flag = "-- insert region")
    PCD <- run_dt(afsc_con, PClfreq)[!is.na(TONS_LANDED) & TONS_LANDED > 0]
    PCD[, `:=`(YEAR = as.integer(YEAR), MONTH = as.integer(MONTH), AREA = as.numeric(AREA))]
    PCD <- PCD[YEAR >= 2011L & YEAR <= as.integer(ly)]
    pcd_by <- intersect(
      c("SPECIES", "YEAR", "GEAR", "AREA", "MONTH", "HDAY", "CRUISE", "PERMIT", "VESSEL",
        "HAUL_JOIN", "LANDING_REPORT_ID", "SEX", "LENGTH"),
      names(PCD)
    )
    PCD <- PCD[, .(
      TONS_LANDED   = max(TONS_LANDED),
      SUM_FREQUENCY = sum(SUM_FREQUENCY)
    ), by = pcd_by]
    PCD[, `:=`(QUARTER = (MONTH - 1L) %/% 3L + 1L, AREA2 = trunc(AREA / 10) * 10)]
    PCD[AREA2 == 500, AREA2 := 510]
    assign_avewt_inplace(PCD, avwt_tables)
    has_vessel_col <- "VESSEL" %in% names(PCD)
    PCD[, `:=`(
      EXTRAPOLATED_WEIGHT = TONS_LANDED * 1000,
      NUMB                = (TONS_LANDED * 1000) / AVEWT,
      VES_AKR_ADFG        = if (has_vessel_col) data.table::fifelse(!is.na(VESSEL), VESSEL, PERMIT) else PERMIT,
      SOURCE              = "PORT_C",
      VESSEL_UID          = paste0(
        "PORT_C_V_",
        if (has_vessel_col) {
          data.table::fifelse(!is.na(VESSEL) & nzchar(as.character(VESSEL)), as.character(VESSEL), as.character(PERMIT))
        } else {
          as.character(PERMIT)
        }
      )
    )]
    PORTCL <- PCD[, std_cols, with = FALSE]

    ALL_DATA <- data.table::rbindlist(list(OBS_DATA, PORTAL, PORTBL, PORTCL, PORTDL), use.names = TRUE, fill = TRUE)
  } else {
    ALL_DATA <- OBS_DATA
  }

  ## 3. Blend / Catch-Accounting Total Fishery Catch (Domestic + Foreign)
  catch_q <- readLines(resolve_sql_path("dom_catch.sql", sql_dir))
  catch_q <- sql_filter(sql_precode = "<=", x = ly, sql_code = catch_q, flag = "-- insert year")
  catch_q <- sql_filter(sql_precode = "IN", x = species_catch, sql_code = catch_q, flag = "-- insert species_catch")
  catch_q <- sql_filter(sql_precode = "IN", x = sp_area, sql_code = catch_q, flag = "-- insert subarea")
  CATCH <- run_dt(akfin_con, catch_q)

  foreign_catch_area <- switch(
    sp_area,
    "BS"  = "LIKE '%BERING%'",
    "AI"  = "LIKE '%ALEUTIANS%'",
    "GOA" = "IN ('KODIAK','YAKUTAT', 'SHUMAGIN','S.E. ALASKA', 'SHELIKOF STR.','CHIRIKOF')"
  )
  fcatch_q <- readLines(resolve_sql_path("for_catch.sql", sql_dir))
  fcatch_q <- sql_filter(sql_precode = "IN", x = for_species_catch, sql_code = fcatch_q, flag = "-- insert species_catch")
  fcatch_q <- sql_add(x = foreign_catch_area, sql_code = fcatch_q, flag = "-- insert subarea")
  FCATCH <- run_dt(afsc_con, fcatch_q)
  FCATCH[, AREA := as.numeric(AREA)]
  FCATCH[AREA < 100, AREA := AREA * 10]

  CATCH_ALL <- data.table::rbindlist(list(FCATCH, CATCH), use.names = TRUE, fill = TRUE)
  CATCH_ALL <- CATCH_ALL[as.integer(YEAR) <= as.integer(ly)]

  ## 4. Optional Observer Fishery Age Pull (Domestic + Foreign)
  AGE_ALL <- NULL
  if (AGE) {
    dage_q <- readLines(resolve_sql_path("dom_age.sql", sql_dir))
    dage_q <- sql_add(x = region, sql_code = dage_q, flag = "-- insert region")
    dage_q <- sql_filter(sql_precode = "IN", x = species, sql_code = dage_q, flag = "-- insert species")
    DAGE <- run_dt(akfin_con, dage_q)[as.integer(YEAR) <= as.integer(ly)]
    if (!PORT) {
      DAGE <- DAGE[!startsWith(as.character(HAUL_JOIN), "P")]
    }

    fage_q <- readLines(resolve_sql_path("for_age.sql", sql_dir))
    fage_q <- sql_add(x = region, sql_code = fage_q, flag = "-- insert region")
    fage_q <- sql_filter(sql_precode = "IN", x = species, sql_code = fage_q, flag = "-- insert species")
    FAGE <- run_dt(afsc_con, fage_q)[as.integer(YEAR) <= as.integer(ly)]

    AGE_ALL <- data.table::rbindlist(list(FAGE, DAGE), use.names = TRUE, fill = TRUE)
  }

  compute_catch_compositions(
    all_length_dt = ALL_DATA,
    catch_dt      = CATCH_ALL,
    avwt_tables   = avwt_tables,
    species       = species,
    SEX           = SEX,
    min_lengths   = min_lengths,
    len_bins      = len_bins,
    AGE           = AGE,
    age_dt        = AGE_ALL,
    min_age       = min_age,
    max_age       = max_age,
    alk_by_gear   = alk_by_gear,
    boot_ess      = boot_ess,
    boot_n        = boot_n,
    boot_seed     = boot_seed,
    default_deff  = default_deff
  )
}
