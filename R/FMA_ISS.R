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
#' Populates columns `AVEWT` (`kg / fish`) and `AVEWT_TIER` (`1L`--`7L`) on `dt`
#' using a consistent gear-first fallback hierarchy:
#' `1 = YAGM`, `2 = YGM`, `3 = YGQ`, `4 = YAM`, `5 = YAQ`, `6 = YG`, `7 = Y`.
#' Tiers `1, 2, 3, 6` preserve gear selectivity (`POT` vs. `TRW` vs. `HAL`),
#' whereas Tiers `4, 5, 7` cross-impute across gears.
#'
#' @param dt A `data.table` containing `YEAR`, `AREA2`, `GEAR`, `QUARTER`, and `MONTH`.
#' @param avwt Named list of lookup tables returned by [build_avewt_hierarchy()].
#'
#' @return Modified `data.table` `dt` with columns `AVEWT` and `AVEWT_TIER` added in-place.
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

  dt[, AVEWT_TIER := data.table::fcase(
    !is.na(.wt_yagm), 1L,
    !is.na(.wt_ygm),  2L,
    !is.na(.wt_ygq),  3L,
    !is.na(.wt_yam),  4L,
    !is.na(.wt_yaq),  5L,
    !is.na(.wt_yg),   6L,
    !is.na(.wt_y),    7L,
    default = NA_integer_
  )]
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
  n_k <- length(p_hat)
  na_vec <- rep(NA_real_, n_k)
  B <- ncol(P_boot)
  if (is.null(B) || B < 2L || sum(p_hat) <= 0) {
    return(list(
      iss_hm = NA_real_,
      iss_vr = NA_real_,
      mc_cv  = NA_real_,
      p_bar  = na_vec,
      p_sd   = na_vec,
      ci_lo  = na_vec,
      ci_hi  = na_vec
    ))
  }

  # Bin-level bootstrap mean, SD, and Type-7 95% percentile envelope via partial Quickselect
  p_bar <- rowMeans(P_boot)
  var_k <- rowSums((P_boot - p_bar)^2) / (B - 1L)
  p_sd  <- sqrt(pmax(0.0, var_k))

  ci_lo <- numeric(n_k)
  ci_hi <- numeric(n_k)
  idx_lo <- 1.0 + (B - 1L) * 0.025
  lo_f   <- as.integer(floor(idx_lo))
  lo_c   <- as.integer(ceiling(idx_lo))
  lo_w   <- idx_lo - lo_f
  idx_hi <- 1.0 + (B - 1L) * 0.975
  hi_f   <- as.integer(floor(idx_hi))
  hi_c   <- as.integer(ceiling(idx_hi))
  hi_w   <- idx_hi - hi_f
  part_idx <- unique(c(lo_f, lo_c, hi_f, hi_c))

  nz_rows <- which(p_bar > 0.0)
  for (k in nz_rows) {
    rk <- sort.int(P_boot[k, ], partial = part_idx)
    ci_lo[k] <- (1.0 - lo_w) * rk[lo_f] + lo_w * rk[lo_c]
    ci_hi[k] <- (1.0 - hi_w) * rk[hi_f] + hi_w * rk[hi_c]
  }

  # Multinomial single-fish dispersion per replicate: sum_k p_k^(b) * (1 - p_k^(b))
  num_b <- colSums(P_boot * (1.0 - P_boot))
  # Squared deviation from point estimate: sum_k (p_k^(b) - p_hat_k)^2
  den_b <- colSums((P_boot - p_hat)^2)

  valid <- num_b > 1e-12 & den_b >= 0
  if (!any(valid) || all(den_b[valid] <= 1e-15)) {
    return(list(
      iss_hm = NA_real_,
      iss_vr = NA_real_,
      mc_cv  = NA_real_,
      p_bar  = p_bar,
      p_sd   = p_sd,
      ci_lo  = ci_lo,
      ci_hi  = ci_hi
    ))
  }

  inv_ess  <- den_b[valid] / num_b[valid]
  mean_inv <- mean(inv_ess)
  iss_hm   <- if (mean_inv > 1e-15) 1.0 / mean_inv else NA_real_
  mc_cv    <- if (length(inv_ess) >= 2L && mean_inv > 1e-15) {
    stats::sd(inv_ess) / (mean_inv * sqrt(length(inv_ess)))
  } else {
    NA_real_
  }

  # Direct Variance-Ratio cross-check across replicates
  sum_var <- sum(var_k)
  num_vr  <- sum(p_bar * (1.0 - p_bar))
  iss_vr  <- if (sum_var > 1e-15 && num_vr > 1e-12) num_vr / sum_var else NA_real_

  list(
    iss_hm = iss_hm,
    iss_vr = iss_vr,
    mc_cv  = mc_cv,
    p_bar  = p_bar,
    p_sd   = p_sd,
    ci_lo  = ci_lo,
    ci_hi  = ci_hi
  )
}

#' Conditional ISS & Envelope Calculator for CAAL and CLAA Replicate Slices
#'
#' Handles sparse length-bin or age-class slices where some bootstrap draws may
#' contain zero specimens (`P_boot[1, b] < 0` sentinel) or where 100% of observed
#' specimens fall in a single bin (`num_hat == 0`, e.g., juvenile CAAL bins).
#' Uses the Hulson et al. (2012, Eq. 4) / Stewart & Hamel (2014) plugin
#' multinomial reference dispersion `sum(p_hat * (1 - p_hat))` so small-sample
#' boundary draws (`(1, 0, ...)`) remain finite and unbiased down to `n = 1`.
#' @noRd
calc_cond_iss_from_replicates <- function(
  p_hat,
  P_boot,
  n_samp_cap = NA_real_,
  deff_fallback = 1.0,
  cap_at_nsamp = FALSE
) {
  n_k <- length(p_hat)
  na_vec <- rep(NA_real_, n_k)
  B_tot <- ncol(P_boot)
  if (is.null(B_tot) || B_tot < 2L || sum(p_hat) <= 0) {
    return(list(
      iss_hm = NA_real_, iss_vr = NA_real_, mc_cv = NA_real_, pos_prop = NA_real_,
      p_bar = na_vec, p_sd = na_vec, ci_lo = na_vec, ci_hi = na_vec
    ))
  }

  pos_cols <- which(P_boot[1L, ] >= 0.0)
  B_pos    <- length(pos_cols)
  pos_prop <- B_pos / B_tot
  if (B_pos == 0L) {
    return(list(
      iss_hm = NA_real_, iss_vr = NA_real_, mc_cv = NA_real_, pos_prop = 0.0,
      p_bar = na_vec, p_sd = na_vec, ci_lo = na_vec, ci_hi = na_vec
    ))
  }

  P_sub <- P_boot[, pos_cols, drop = FALSE]
  p_bar <- rowMeans(P_sub)

  if (B_pos >= 2L) {
    var_k <- rowSums((P_sub - p_bar)^2) / (B_pos - 1L)
    p_sd  <- sqrt(pmax(0.0, var_k))

    ci_lo  <- numeric(n_k)
    ci_hi  <- numeric(n_k)
    idx_lo <- 1.0 + (B_pos - 1L) * 0.025
    lo_f   <- as.integer(floor(idx_lo))
    lo_c   <- as.integer(ceiling(idx_lo))
    lo_w   <- idx_lo - lo_f
    idx_hi <- 1.0 + (B_pos - 1L) * 0.975
    hi_f   <- as.integer(floor(idx_hi))
    hi_c   <- as.integer(ceiling(idx_hi))
    hi_w   <- idx_hi - hi_f
    part_idx <- unique(c(lo_f, lo_c, hi_f, hi_c))

    for (k in which(p_bar > 0.0)) {
      rk <- sort.int(P_sub[k, ], partial = part_idx)
      ci_lo[k] <- (1.0 - lo_w) * rk[lo_f] + lo_w * rk[lo_c]
      ci_hi[k] <- (1.0 - hi_w) * rk[hi_f] + hi_w * rk[hi_c]
    }
  } else {
    var_k <- numeric(n_k)
    p_sd  <- numeric(n_k)
    ci_lo <- P_sub[, 1L]
    ci_hi <- P_sub[, 1L]
  }

  d_fb <- if (!is.na(deff_fallback) && deff_fallback >= 1.0) deff_fallback else 1.0
  fb_ess <- if (!is.na(n_samp_cap) && n_samp_cap > 0) {
    min(as.numeric(n_samp_cap), max(1.0, as.numeric(n_samp_cap) / d_fb))
  } else {
    1.0
  }

  num_hat <- sum(p_hat * (1.0 - p_hat))
  if (num_hat <= 1e-12 || B_pos < 2L) {
    return(list(
      iss_hm = fb_ess, iss_vr = fb_ess, mc_cv = 0.0, pos_prop = pos_prop,
      p_bar = p_bar, p_sd = p_sd, ci_lo = ci_lo, ci_hi = ci_hi
    ))
  }

  z_b    <- colSums((P_sub - p_hat)^2) / num_hat
  mean_z <- mean(z_b)
  if (mean_z <= 1e-15) {
    iss_hm <- fb_ess
    mc_cv  <- 0.0
  } else {
    iss_hm <- 1.0 / mean_z
    mc_cv  <- stats::sd(z_b) / (mean_z * sqrt(B_pos))
  }

  sum_var <- sum(var_k)
  num_vr  <- sum(p_bar * (1.0 - p_bar))
  iss_vr  <- if (sum_var > 1e-15 && num_vr > 1e-12) num_vr / sum_var else iss_hm

  if (isTRUE(cap_at_nsamp) && !is.na(n_samp_cap) && n_samp_cap > 0) {
    iss_hm <- min(iss_hm, as.numeric(n_samp_cap))
    iss_vr <- min(iss_vr, as.numeric(n_samp_cap))
  }

  list(
    iss_hm = iss_hm, iss_vr = iss_vr, mc_cv = mc_cv, pos_prop = pos_prop,
    p_bar = p_bar, p_sd = p_sd, ci_lo = ci_lo, ci_hi = ci_hi
  )
}

#' @noRd
draw_dm_full_vec_r <- function(n_samp, phat, deff) {
  out <- numeric(length(phat))
  pos <- which(phat > 0)
  if (length(pos) == 0L) return(out)
  q_pos <- phat[pos] / sum(phat[pos])
  out[pos] <- draw_dirichlet_multinom_pos(n_samp, q_pos, deff)
  out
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
normalize_alk_borrow <- function(alk_borrow) {
  if (length(alk_borrow) > 1L) alk_borrow <- alk_borrow[[1L]]
  val <- tolower(trimws(as.character(alk_borrow)))
  if (val %in% c("omit", "annual", "1")) val <- "none"
  if (val == "2") val <- "ialk"
  if (val == "4") val <- "pool"
  match.arg(val, c("none", "ialk", "pool"))
}

#' @noRd
normalize_conditional <- function(conditional) {
  if (is.null(conditional) || length(conditional) == 0L) return("none")
  if (length(conditional) > 1L) conditional <- conditional[[1L]]
  val <- tolower(trimws(as.character(conditional)))
  if (val %in% c("false", "0", "no")) val <- "none"
  match.arg(val, c("none", "caal", "claa", "both"))
}

#' Estimate Hierarchical Ultimate-Cluster Design Effect for Single-Vessel CAAL Bins
#' @noRd
estimate_caal_deff_hierarchy <- function(ages_binned, default_caal_deff = 1.5) {
  dt <- data.table::copy(ages_binned)
  bin_meta <- dt[, .(
    N_BIN = .N,
    V_CNT = data.table::uniqueN(VESSEL_UID)
  ), by = .(YEAR, GEAR, LEN_BIN, L_COARSE)]
  mv_bins <- bin_meta[V_CNT >= 2L & N_BIN >= 2L]
  if (nrow(mv_bins) == 0L) {
    return(list(YGC = NULL, YC = NULL, GC = NULL, Y = NULL, global = default_caal_deff))
  }

  mv <- merge(dt, mv_bins, by = c("YEAR", "GEAR", "LEN_BIN", "L_COARSE"))
  ves_tot <- mv[, .(VES_SNUM = .N), by = .(YEAR, GEAR, LEN_BIN, L_COARSE, N_BIN, V_CNT, VESSEL_UID)]
  ves_tot[, W_VES := VES_SNUM / N_BIN]

  ves_age <- mv[, .(N_VA = .N), by = .(YEAR, GEAR, LEN_BIN, VESSEL_UID, AGE_BIN)]
  ves_age <- merge(ves_age, ves_tot[, .(YEAR, GEAR, LEN_BIN, VESSEL_UID, VES_SNUM)],
                   by = c("YEAR", "GEAR", "LEN_BIN", "VESSEL_UID"))
  ves_age[, Q_VES := N_VA / VES_SNUM]

  bin_q <- mv[, .(Q_BIN = .N / N_BIN[1L]), by = .(YEAR, GEAR, LEN_BIN, L_COARSE, N_BIN, V_CNT, AGE_BIN)]

  ves_grid <- ves_tot[, .(VESSEL_UID = VESSEL_UID, W_VES = W_VES), by = .(YEAR, GEAR, LEN_BIN)]
  full_va  <- merge(ves_grid, bin_q, by = c("YEAR", "GEAR", LEN_BIN = "LEN_BIN"), allow.cartesian = TRUE)
  full_va  <- merge(full_va, ves_age[, .(YEAR, GEAR, LEN_BIN, VESSEL_UID, AGE_BIN, Q_VES)],
                    by = c("YEAR", "GEAR", "LEN_BIN", "VESSEL_UID", "AGE_BIN"), all.x = TRUE)
  full_va[is.na(Q_VES), Q_VES := 0.0]

  v_bet <- full_va[, .(
    SUM_W2_DIFF2 = sum((W_VES^2) * ((Q_VES - Q_BIN)^2))
  ), by = .(YEAR, GEAR, LEN_BIN, L_COARSE, N_BIN, V_CNT)]
  v_srs <- bin_q[, .(
    SUM_Q_1MQ = sum(Q_BIN * (1.0 - Q_BIN))
  ), by = .(YEAR, GEAR, LEN_BIN)]

  b_deff <- merge(v_bet, v_srs, by = c("YEAR", "GEAR", "LEN_BIN"))
  b_deff <- b_deff[SUM_Q_1MQ > 1e-10]
  if (nrow(b_deff) == 0L) {
    return(list(YGC = NULL, YC = NULL, GC = NULL, Y = NULL, global = default_caal_deff))
  }

  b_deff[, V_BETWEEN := (V_CNT / (V_CNT - 1.0)) * SUM_W2_DIFF2]
  b_deff[, V_SRS := SUM_Q_1MQ / N_BIN]
  b_deff[, DEFF_B := pmin(50.0, pmax(1.0, V_BETWEEN / V_SRS))]

  list(
    YGC    = b_deff[, .(DEFF = stats::weighted.mean(DEFF_B, N_BIN)), by = .(YEAR, GEAR, L_COARSE)],
    YC     = b_deff[, .(DEFF = stats::weighted.mean(DEFF_B, N_BIN)), by = .(YEAR, L_COARSE)],
    GC     = b_deff[, .(DEFF = stats::weighted.mean(DEFF_B, N_BIN)), by = .(GEAR, L_COARSE)],
    Y      = b_deff[, .(DEFF = stats::weighted.mean(DEFF_B, N_BIN)), by = .(YEAR)],
    global = b_deff[, stats::weighted.mean(DEFF_B, N_BIN)]
  )
}

#' @noRd
lookup_caal_deff <- function(meta_dt, caal_hier, default_caal_deff = 1.5) {
  s <- data.table::copy(meta_dt)
  s[, c(".dc1", ".dc2", ".dc3", ".dc4") := NA_real_]
  if ("GEAR" %in% names(s) && !is.null(caal_hier$YGC)) {
    s[caal_hier$YGC, on = .(YEAR, GEAR, L_COARSE), .dc1 := i.DEFF]
  }
  if (!is.null(caal_hier$YC)) s[caal_hier$YC, on = .(YEAR, L_COARSE), .dc2 := i.DEFF]
  if ("GEAR" %in% names(s) && !is.null(caal_hier$GC)) {
    s[caal_hier$GC, on = .(GEAR, L_COARSE), .dc3 := i.DEFF]
  }
  if (!is.null(caal_hier$Y))  s[caal_hier$Y,  on = .(YEAR),           .dc4 := i.DEFF]
  glob <- if (!is.null(caal_hier$global) && is.finite(caal_hier$global)) caal_hier$global else default_caal_deff
  s[, DEFF_CAAL_BORROW := data.table::fcoalesce(.dc1, .dc2, .dc3, .dc4, as.numeric(glob))]
  s$DEFF_CAAL_BORROW
}

#' Compute Empirical Conditional Age-at-Length (CAAL) Compositions
#' @noRd
compute_caal_compositions <- function(
  ages,
  target_bins,
  SEX,
  min_age,
  max_age,
  min_cond_samp = 1L,
  alk_bin_fallback_cm = 5L
) {
  min_n <- max(1L, as.integer(round(min_cond_samp)))
  bw    <- max(1L, as.integer(alk_bin_fallback_cm))
  age_vec <- seq.int(as.integer(min_age), as.integer(max_age))

  ag <- data.table::copy(ages)
  ag[, LEN_BIN := map_to_len_bins(LENGTH, target_bins)]
  ag[, L_COARSE := floor(LEN_BIN / bw) * bw]

  caal_hier <- estimate_caal_deff_hierarchy(ag, default_caal_deff = 1.5)

  build_caal_one <- function(dt_in, grp_cols) {
    meta <- dt_in[, .(
      NSAMP_BIN   = .N,
      NHAUL_BIN   = data.table::uniqueN(HAUL_UID),
      NVESSEL_BIN = data.table::uniqueN(VESSEL_UID),
      L_COARSE    = L_COARSE[1L]
    ), by = grp_cols]
    meta <- meta[NSAMP_BIN >= min_n]
    if (nrow(meta) == 0L) return(data.table::data.table())

    meta[, DEFF_CAAL_BORROW := lookup_caal_deff(meta, caal_hier, default_caal_deff = 1.5)]
    meta[, L_COARSE := NULL]
    data.table::setorderv(meta, grp_cols)
    meta[, SLICE_ID := .I]

    cnt <- dt_in[, .(N_AGE = .N), by = c(grp_cols, "AGE_BIN")]
    cnt <- merge(cnt, meta[, c(grp_cols, "SLICE_ID", "NSAMP_BIN"), with = FALSE], by = grp_cols)
    cnt[, FREQ := N_AGE / NSAMP_BIN]

    grid <- meta[, .(AGE = age_vec), by = c(grp_cols, "SLICE_ID", "NSAMP_BIN", "NHAUL_BIN", "NVESSEL_BIN", "DEFF_CAAL_BORROW")]
    out <- merge(grid, cnt[, .(SLICE_ID, AGE = AGE_BIN, FREQ)], by = c("SLICE_ID", "AGE"), all.x = TRUE)
    out[is.na(FREQ), FREQ := 0.0]
    out[, SLICE_ID := NULL]
    out[, `:=`(
      BootESS = NA_real_, BootESS_VR = NA_real_, BootESS_MC_CV = NA_real_,
      BOOT_POS_PROP = NA_real_, BOOT_MEAN = NA_real_, BOOT_SD = NA_real_,
      CI_LO = NA_real_, CI_HI = NA_real_
    )]
    data.table::setnames(out, "LEN_BIN", "LENGTH")
    ord_cols <- c(sub("^LEN_BIN$", "LENGTH", grp_cols), "AGE")
    data.table::setcolorder(
      out,
      c(ord_cols, "FREQ", "NSAMP_BIN", "NHAUL_BIN", "NVESSEL_BIN", "DEFF_CAAL_BORROW",
        "BootESS", "BootESS_VR", "BootESS_MC_CV", "BOOT_POS_PROP",
        "BOOT_MEAN", "BOOT_SD", "CI_LO", "CI_HI")
    )
    data.table::setorderv(out, ord_cols)
    out
  }

  grp_s <- if (!SEX) c("YEAR", "LEN_BIN") else c("YEAR", "SEX", "LEN_BIN")
  grp_g <- if (!SEX) c("YEAR", "GEAR", "LEN_BIN") else c("YEAR", "GEAR", "SEX", "LEN_BIN")

  list(
    caal_single  = build_caal_one(ag, grp_s),
    caal_by_gear = build_caal_one(ag, grp_g)
  )
}

#' @noRd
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

#' @noRd
norm_alk_coarse_nearest <- function(cnt_yc) {
  rs <- rowSums(cnt_yc)
  out <- matrix(0.0, nrow = nrow(cnt_yc), ncol = ncol(cnt_yc))
  pos <- which(rs > 0)
  if (length(pos) == 0L) return(out)
  out[pos, ] <- cnt_yc[pos, , drop = FALSE] / rs[pos]
  miss <- which(rs <= 0)
  if (length(miss) > 0L) {
    nearest_pos <- pos[vapply(miss, function(m) which.min(abs(pos - m)), integer(1L))]
    out[miss, ] <- out[nearest_pos, , drop = FALSE]
  }
  out
}

#' Build column-normalized Gaussian length-smoothing kernel for IALK G = P(L | A)
#' @noRd
make_ialk_smoother <- function(max_raw_len, smooth_sd = 1.5) {
  if (is.na(smooth_sd) || smooth_sd <= 0) {
    S_kern <- diag(1.0, max_raw_len) + 1e-10
  } else {
    d_mat <- outer(seq_len(max_raw_len), seq_len(max_raw_len), "-")
    S_kern <- exp(-0.5 * (d_mat / smooth_sd)^2) + 1e-10
  }
  sweep(S_kern, 2L, colSums(S_kern), "/")
}

#' Convert raw length-by-age counts into column-normalized P(L | A) with subgroup fallback
#' @noRd
counts_to_ialk_G <- function(cnt_mat, S_kern, fallback_G = NULL, min_col_n = 5L) {
  col_n <- colSums(cnt_mat)
  sm <- S_kern %*% cnt_mat
  if (is.null(fallback_G)) {
    G <- matrix(0.0, nrow = nrow(cnt_mat), ncol = ncol(cnt_mat))
    act <- which(col_n > 0)
    if (length(act) > 0L) {
      G[, act] <- sweep(sm[, act, drop = FALSE], 2L, colSums(sm[, act, drop = FALSE]), "/")
    }
    return(G)
  }
  G <- fallback_G
  act <- which(col_n >= min_col_n)
  if (length(act) > 0L) {
    G[, act] <- sweep(sm[, act, drop = FALSE], 2L, colSums(sm[, act, drop = FALSE]), "/")
  }
  G
}

#' Kimura & Chikuni (1987) / Hoenig & Heisey (1987) Iterated ALK EM solver
#' @noRd
solve_ialk_em <- function(p_len, G_mat, max_iter = 200L, tol = 1e-7) {
  K <- ncol(G_mat)
  out <- numeric(K)
  tot_p <- sum(p_len)
  if (tot_p <= 0) return(out)
  act <- which(colSums(G_mat) > 0)
  if (length(act) == 0L) return(out)
  if (length(act) == 1L) {
    out[act] <- 1.0
    return(out)
  }
  pos_l <- which(p_len > 0)
  p_pos <- p_len[pos_l] / tot_p
  G_sub <- G_mat[pos_l, act, drop = FALSE]

  n_act <- length(act)
  pi_vec <- rep.int(1.0 / n_act, n_act)
  for (iter in seq_len(max_iter)) {
    denom <- as.numeric(G_sub %*% pi_vec)
    denom[denom < 1e-30] <- 1e-30
    pi_new <- pi_vec * as.numeric(crossprod(G_sub, p_pos / denom))
    s_new <- sum(pi_new)
    if (s_new <= 0) break
    pi_new <- pi_new / s_new
    if (max(abs(pi_new - pi_vec)) < tol) {
      pi_vec <- pi_new
      break
    }
    pi_vec <- pi_new
  }
  out[act] <- pi_vec
  out
}

#' Deconvolve unsexed or sexed 1-cm length vector via IALK
#' @noRd
deconvolve_ialk_vec <- function(p_raw_vec, max_raw_len, use_sex, G_base, G_sex_list = NULL, max_iter = 200L, tol = 1e-7) {
  K_ages <- ncol(G_base)
  if (!use_sex) {
    v <- solve_ialk_em(p_raw_vec, G_base, max_iter = max_iter, tol = tol)
    sv <- sum(v)
    return(if (sv > 0) v / sv else v)
  }
  p1 <- p_raw_vec[1:max_raw_len]
  p2 <- p_raw_vec[(max_raw_len + 1L):(2L * max_raw_len)]
  p3 <- p_raw_vec[(2L * max_raw_len + 1L):(3L * max_raw_len)]
  s1 <- sum(p1); s2 <- sum(p2); s3 <- sum(p3)
  v1 <- if (s1 > 0) s1 * solve_ialk_em(p1, G_sex_list[[1L]], max_iter = max_iter, tol = tol) else numeric(K_ages)
  v2 <- if (s2 > 0) s2 * solve_ialk_em(p2, G_sex_list[[2L]], max_iter = max_iter, tol = tol) else numeric(K_ages)
  v3 <- if (s3 > 0) s3 * solve_ialk_em(p3, G_base,           max_iter = max_iter, tol = tol) else numeric(K_ages)
  va <- c(v1, v2, v3)
  sa <- sum(va)
  if (sa > 0) va / sa else va
}

#' Project unsexed or sexed 1-cm length vector through forward ALK matrices
#' @noRd
project_forward_alk_vec <- function(p_raw_vec, max_raw_len, use_sex, prob_base, prob_s1 = NULL, prob_s2 = NULL) {
  if (!use_sex) {
    v <- as.numeric(crossprod(p_raw_vec, prob_base))
    sv <- sum(v)
    return(if (sv > 0) v / sv else v)
  }
  v1 <- as.numeric(crossprod(p_raw_vec[1:max_raw_len], prob_s1))
  v2 <- as.numeric(crossprod(p_raw_vec[(max_raw_len + 1L):(2L * max_raw_len)], prob_s2))
  v3 <- as.numeric(crossprod(p_raw_vec[(2L * max_raw_len + 1L):(3L * max_raw_len)], prob_base))
  va <- c(v1, v2, v3)
  sa <- sum(va)
  if (sa > 0) va / sa else va
}

#' Check / load compiled C bootstrap kernel if available
#' @noRd
has_c_bootstrap_kernel <- function() {
  if (identical(getOption("fmacomp.use_c", TRUE), FALSE)) return(FALSE)
  if ("fmacomp" %in% names(getLoadedDLLs()) &&
      is.loaded("C_run_three_stage_bootstrap", PACKAGE = "fmacomp")) {
    return(TRUE)
  }
  if (is.loaded("C_run_three_stage_bootstrap")) return(TRUE)

  ext <- .Platform$dynlib.ext
  for (cand in c(file.path("src", paste0("fmacomp", ext)),
                 file.path("src", paste0("bootstrap_kernel", ext)),
                 file.path("..", "src", paste0("fmacomp", ext)),
                 file.path("..", "src", paste0("bootstrap_kernel", ext)))) {
    if (file.exists(cand)) {
      try(dyn.load(cand), silent = TRUE)
      if (is.loaded("C_run_three_stage_bootstrap")) return(TRUE)
    }
  }
  FALSE
}

#' Project CLAA slices in pure-R CSR fallback (exact mirror of `project_claa_slices_c`)
#' @noRd
project_claa_slices_r <- function(
  p_raw_vec, max_raw_len, K_bins, K_ages, use_sex, raw_to_bin, mode_ialk,
  prob_base = NULL, prob_s1 = NULL, prob_s2 = NULL,
  G_base = NULL, G_s_list = NULL, pi_age = NULL,
  sl_out, sl_sex, sl_age, boot_claa, b_col
) {
  n_slices <- length(sl_out)
  if (n_slices == 0L) return(boot_claa)
  n_sx <- if (use_sex) 3L else 1L
  jbin_list <- vector("list", n_sx)

  for (sx in seq_len(n_sx)) {
    p_sl <- if (use_sex) p_raw_vec[((sx - 1L) * max_raw_len + 1L):(sx * max_raw_len)] else p_raw_vec
    jb <- matrix(0.0, nrow = K_bins, ncol = K_ages)
    pos_l <- which(p_sl > 0)

    if (!mode_ialk) {
      pr_mat <- if (!use_sex || sx == 3L) prob_base else if (sx == 1L) prob_s1 else prob_s2
      for (l in pos_l) {
        kb <- raw_to_bin[l]
        jb[kb, ] <- jb[kb, ] + p_sl[l] * pr_mat[l, ]
      }
    } else {
      G_mat <- if (!use_sex || sx == 3L) G_base else G_s_list[[sx]]
      pi_sl <- if (use_sex) pi_age[((sx - 1L) * K_ages + 1L):(sx * K_ages)] else pi_age
      if (sum(pi_sl) > 0 && length(pos_l) > 0L) {
        for (l in pos_l) {
          g_pi <- G_mat[l, ] * pi_sl
          den  <- sum(g_pi)
          if (den > 1e-30) {
            kb <- raw_to_bin[l]
            jb[kb, ] <- jb[kb, ] + (p_sl[l] / den) * g_pi
          }
        }
      }
    }
    jbin_list[[sx]] <- jb
  }

  for (s_i in seq_len(n_slices)) {
    out_idx <- sl_out[s_i]
    sx_i    <- if (use_sex) sl_sex[s_i] else 1L
    ag_i    <- sl_age[s_i]
    col_v   <- jbin_list[[sx_i]][, ag_i]
    cs      <- sum(col_v)
    if (cs > 1e-15) {
      boot_claa[[out_idx]][, b_col] <- col_v / cs
    }
  }
  boot_claa
}

#' Pure-R CSR single-pass fallback matching `C_run_three_stage_bootstrap` RNG & math
#' @noRd
run_bootstrap_csr_r <- function(c_args) {
  B          <- c_args[[1L]]
  n_cells    <- c_args[[2L]]
  n_years    <- c_args[[3L]]
  n_yg       <- c_args[[4L]]
  n_strata   <- c_args[[5L]]
  use_sex    <- as.logical(c_args[[6L]])
  s_year_idx <- c_args[[7L]]  + 1L
  s_yg_idx   <- c_args[[8L]]  + 1L
  s_tons     <- c_args[[9L]]
  s_tnum_obs <- c_args[[10L]]
  s_deff     <- c_args[[11L]]
  s_v_start  <- c_args[[12L]] + 1L
  s_v_count  <- c_args[[13L]]
  v_h_start  <- c_args[[14L]] + 1L
  v_h_count  <- c_args[[15L]]
  h_snum     <- c_args[[16L]]
  h_stons    <- c_args[[17L]]
  h_sfreq    <- c_args[[18L]]
  h_ptr      <- c_args[[19L]]
  h_cell     <- c_args[[20L]] + 1L
  h_raw      <- c_args[[21L]] + 1L
  h_prb      <- c_args[[22L]]
  has_age    <- as.logical(c_args[[23L]])

  boot_y      <- lapply(seq_len(n_years), function(i) matrix(0.0, nrow = n_cells, ncol = B))
  boot_yg     <- lapply(seq_len(n_yg),    function(i) matrix(0.0, nrow = n_cells, ncol = B))
  boot_ay     <- NULL
  boot_ayg    <- NULL
  boot_caal_s <- NULL
  boot_caal_g <- NULL
  boot_claa_s <- NULL
  boot_claa_g <- NULL
  do_caal     <- FALSE
  do_claa     <- FALSE

  if (has_age) {
    aa              <- c_args[[24L]]
    max_raw_len     <- aa[[1L]]
    n_raw_cells     <- aa[[2L]]
    K_ages          <- aa[[3L]]
    n_age_cells     <- aa[[4L]]
    n_coarse        <- aa[[5L]]
    l_to_coarse     <- aa[[6L]]  + 1L
    alk_by_gear     <- as.logical(aa[[7L]])
    alk_borrow_code <- aa[[8L]]
    ialk_max_iter   <- aa[[9L]]
    ialk_tol        <- aa[[10L]]
    S_kern_boot     <- if (length(aa[[11L]]) > 0L) matrix(aa[[11L]], nrow = max_raw_len, ncol = max_raw_len) else NULL
    n_spec_years    <- aa[[12L]]
    spec_is_annual  <- as.logical(aa[[13L]])
    spec_lf_yi      <- aa[[14L]] + 1L
    spec_af_yi      <- aa[[15L]] + 1L
    spec_yg_start   <- aa[[16L]] + 1L
    spec_yg_count   <- aa[[17L]]
    ag_gear_id      <- aa[[18L]] + 1L
    ag_v_start      <- aa[[19L]] + 1L
    ag_v_count      <- aa[[20L]]
    av_h_start      <- aa[[21L]] + 1L
    av_h_count      <- aa[[22L]]
    ah_tot          <- aa[[23L]]
    ah_ptr          <- aa[[24L]]
    ao_len          <- aa[[25L]] + 1L
    ao_sex          <- aa[[26L]] + 1L
    ao_age          <- aa[[27L]] + 1L
    ao_prb          <- aa[[28L]]
    n_af_years      <- aa[[29L]]
    n_af_yg         <- aa[[30L]]
    spec_afg_start  <- aa[[31L]] + 1L
    spec_afg_count  <- aa[[32L]]
    afg_ann_out_idx <- aa[[33L]] + 1L
    afg_ann_gear_id <- aa[[34L]] + 1L
    afg_ann_lf_gi   <- aa[[35L]] + 1L
    n_borrow_years  <- aa[[36L]]
    bor_af_yi       <- aa[[37L]] + 1L
    bor_lf_yi       <- aa[[38L]] + 1L
    n_bor_afg       <- aa[[39L]]
    afg_bor_out_idx <- aa[[40L]] + 1L
    afg_bor_gear_id <- aa[[41L]] + 1L
    afg_bor_lf_gi   <- aa[[42L]] + 1L

    boot_ay  <- lapply(seq_len(n_af_years), function(i) matrix(0.0, nrow = n_age_cells, ncol = B))
    boot_ayg <- lapply(seq_len(n_af_yg),    function(i) matrix(0.0, nrow = n_age_cells, ncol = B))
    need_pool_boot <- alk_borrow_code > 0L && n_borrow_years > 0L

    if (length(aa) >= 79L) {
      do_caal           <- as.logical(aa[[43L]])
      do_claa           <- as.logical(aa[[44L]])
      K_bins            <- aa[[45L]]
      raw_to_bin        <- aa[[46L]] + 1L

      n_caal_s          <- aa[[47L]]
      spec_caal_s_start <- aa[[48L]] + 1L
      spec_caal_s_count <- aa[[49L]]
      caal_s_mv_out     <- aa[[50L]] + 1L
      caal_s_mv_sex     <- aa[[51L]] + 1L
      caal_s_mv_bin     <- aa[[52L]] + 1L
      caal_s_v1_out     <- aa[[53L]] + 1L
      caal_s_v1_nsamp   <- aa[[54L]]
      caal_s_v1_deff    <- aa[[55L]]
      caal_s_v1_phat    <- aa[[56L]]

      n_caal_g          <- aa[[57L]]
      spec_caal_g_start <- aa[[58L]] + 1L
      spec_caal_g_count <- aa[[59L]]
      caal_g_mv_out     <- aa[[60L]] + 1L
      caal_g_mv_gear    <- aa[[61L]] + 1L
      caal_g_mv_sex     <- aa[[62L]] + 1L
      caal_g_mv_bin     <- aa[[63L]] + 1L
      caal_g_v1_out     <- aa[[64L]] + 1L
      caal_g_v1_nsamp   <- aa[[65L]]
      caal_g_v1_deff    <- aa[[66L]]
      caal_g_v1_phat    <- aa[[67L]]

      n_claa_s          <- aa[[68L]]
      afy_claa_s_start  <- aa[[69L]] + 1L
      afy_claa_s_count  <- aa[[70L]]
      claa_s_out        <- aa[[71L]] + 1L
      claa_s_sex        <- aa[[72L]] + 1L
      claa_s_age        <- aa[[73L]] + 1L

      n_claa_g          <- aa[[74L]]
      afg_claa_g_start  <- aa[[75L]] + 1L
      afg_claa_g_count  <- aa[[76L]]
      claa_g_out        <- aa[[77L]] + 1L
      claa_g_sex        <- aa[[78L]] + 1L
      claa_g_age        <- aa[[79L]] + 1L

      if (do_caal) {
        boot_caal_s <- lapply(seq_len(n_caal_s), function(i) matrix(-1.0, nrow = K_ages, ncol = B))
        boot_caal_g <- lapply(seq_len(n_caal_g), function(i) matrix(-1.0, nrow = K_ages, ncol = B))
      }
      if (do_claa) {
        boot_claa_s <- lapply(seq_len(n_claa_s), function(i) matrix(-1.0, nrow = K_bins, ncol = B))
        boot_claa_g <- lapply(seq_len(n_claa_g), function(i) matrix(-1.0, nrow = K_bins, ncol = B))
      }
    }
  }

  for (b in seq_len(B)) {
    y_mat  <- matrix(0.0, nrow = n_cells, ncol = n_years)
    yg_mat <- matrix(0.0, nrow = n_cells, ncol = n_yg)
    if (has_age) {
      y_raw_mat  <- matrix(0.0, nrow = n_raw_cells, ncol = n_years)
      yg_raw_mat <- matrix(0.0, nrow = n_raw_cells, ncol = n_yg)
    }

    for (s in seq_len(n_strata)) {
      V_s   <- s_v_count[s]
      v_beg <- s_v_start[s]
      yi    <- s_year_idx[s]
      gi    <- s_yg_idx[s]

      if (V_s >= 2L) {
        u_v <- as.integer(stats::rmultinom(1L, size = V_s, prob = rep.int(1.0 / V_s, V_s)))
        q_s_num <- numeric(n_cells)
        if (has_age) q_raw_num <- numeric(n_raw_cells)
        tot_snum  <- 0.0
        tot_stons <- 0.0

        for (v in which(u_v > 0L)) {
          uv <- u_v[v]
          vg <- v_beg + v - 1L
          H_sv  <- v_h_count[vg]
          h_beg <- v_h_start[vg]
          m_h <- if (H_sv == 1L) uv else as.integer(stats::rmultinom(1L, size = uv * H_sv, prob = rep.int(1.0 / H_sv, H_sv)))

          for (h in which(m_h > 0L)) {
            mult <- m_h[h]
            hh <- h_beg + h - 1L
            w_num <- mult * h_snum[hh]
            tot_snum  <- tot_snum  + w_num
            tot_stons <- tot_stons + mult * h_stons[hh]

            p0 <- h_ptr[hh] + 1L
            p1 <- h_ptr[hh + 1L]
            mh <- p1 - p0 + 1L
            draw_sz <- max(1L, as.integer(mult * h_sfreq[hh]))

            if (mh == 1L) {
              q_s_num[h_cell[p0]] <- q_s_num[h_cell[p0]] + w_num
              if (has_age) q_raw_num[h_raw[p0]] <- q_raw_num[h_raw[p0]] + w_num
            } else {
              rng <- p0:p1
              cnt_j <- as.integer(stats::rmultinom(1L, size = draw_sz, prob = h_prb[rng]))
              nz <- which(cnt_j > 0L)
              contrib <- (w_num / draw_sz) * cnt_j[nz]
              for (k in seq_along(nz)) {
                jj <- p0 + nz[k] - 1L
                q_s_num[h_cell[jj]] <- q_s_num[h_cell[jj]] + contrib[k]
                if (has_age) q_raw_num[h_raw[jj]] <- q_raw_num[h_raw[jj]] + contrib[k]
              }
            }
          }
        }

        if (tot_snum > 0) {
          ave_wt_b <- if (tot_stons > 0) (tot_stons * 1000.0) / tot_snum else NA_real_
          tnum_b   <- if (!is.na(ave_wt_b) && ave_wt_b > 0) s_tons[s] / (ave_wt_b / 1000.0) else s_tnum_obs[s]
          wf <- tnum_b / tot_snum
          y_mat[, yi]  <- y_mat[, yi]  + wf * q_s_num
          yg_mat[, gi] <- yg_mat[, gi] + wf * q_s_num
          if (has_age) {
            y_raw_mat[, yi]  <- y_raw_mat[, yi]  + wf * q_raw_num
            yg_raw_mat[, gi] <- yg_raw_mat[, gi] + wf * q_raw_num
          }
        }
      } else {
        H_sv  <- v_h_count[v_beg]
        h_beg <- v_h_start[v_beg]
        deff_b <- s_deff[s]

        if (H_sv == 1L) {
          hh <- h_beg
          p0 <- h_ptr[hh] + 1L
          p1 <- h_ptr[hh + 1L]
          rng <- p0:p1
          q_draw <- draw_dirichlet_multinom_pos(h_sfreq[hh], h_prb[rng], deff_b)
          tnum <- s_tnum_obs[s]
          for (k in seq_along(rng)) {
            v_add <- tnum * q_draw[k]
            if (v_add > 0) {
              jj <- rng[k]
              y_mat[h_cell[jj], yi]  <- y_mat[h_cell[jj], yi]  + v_add
              yg_mat[h_cell[jj], gi] <- yg_mat[h_cell[jj], gi] + v_add
              if (has_age) {
                y_raw_mat[h_raw[jj], yi]  <- y_raw_mat[h_raw[jj], yi]  + v_add
                yg_raw_mat[h_raw[jj], gi] <- yg_raw_mat[h_raw[jj], gi] + v_add
              }
            }
          }
        } else {
          m_h <- as.integer(stats::rmultinom(1L, size = H_sv, prob = rep.int(1.0 / H_sv, H_sv)))
          q_s_num <- numeric(n_cells)
          if (has_age) q_raw_num <- numeric(n_raw_cells)
          tot_snum  <- 0.0
          tot_stons <- 0.0
          s_deff_h <- if (deff_b > 1.0) sqrt(deff_b) else 1.0

          for (h in which(m_h > 0L)) {
            mult <- m_h[h]
            hh <- h_beg + h - 1L
            w_num <- mult * h_snum[hh]
            tot_snum  <- tot_snum  + w_num
            tot_stons <- tot_stons + mult * h_stons[hh]

            p0 <- h_ptr[hh] + 1L
            p1 <- h_ptr[hh + 1L]
            rng <- p0:p1
            q_draw <- draw_dirichlet_multinom_pos(mult * h_sfreq[hh], h_prb[rng], s_deff_h)
            for (k in seq_along(rng)) {
              if (q_draw[k] > 0) {
                jj <- rng[k]
                contrib <- w_num * q_draw[k]
                q_s_num[h_cell[jj]] <- q_s_num[h_cell[jj]] + contrib
                if (has_age) q_raw_num[h_raw[jj]] <- q_raw_num[h_raw[jj]] + contrib
              }
            }
          }

          if (tot_snum > 0) {
            ave_wt_b <- if (tot_stons > 0) (tot_stons * 1000.0) / tot_snum else NA_real_
            tnum_b   <- if (!is.na(ave_wt_b) && ave_wt_b > 0) s_tons[s] / (ave_wt_b / 1000.0) else s_tnum_obs[s]
            wf <- tnum_b / tot_snum
            y_mat[, yi]  <- y_mat[, yi]  + wf * q_s_num
            yg_mat[, gi] <- yg_mat[, gi] + wf * q_s_num
            if (has_age) {
              y_raw_mat[, yi]  <- y_raw_mat[, yi]  + wf * q_raw_num
              yg_raw_mat[, gi] <- yg_raw_mat[, gi] + wf * q_raw_num
            }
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

    if (has_age) {
      for (yi in seq_len(n_years)) {
        cs <- sum(y_raw_mat[, yi])
        if (cs > 0) y_raw_mat[, yi] <- y_raw_mat[, yi] / cs
      }
      for (gi in seq_len(n_yg)) {
        cs <- sum(yg_raw_mat[, gi])
        if (cs > 0) yg_raw_mat[, gi] <- yg_raw_mat[, gi] / cs
      }

      if (need_pool_boot) {
        pool_cnt_all <- matrix(0.0, nrow = max_raw_len, ncol = K_ages)
        pool_cnt_g   <- lapply(1:3, function(i) matrix(0.0, nrow = max_raw_len, ncol = K_ages))
        if (use_sex) {
          pool_cnt_s  <- list(matrix(0.0, max_raw_len, K_ages), matrix(0.0, max_raw_len, K_ages))
          pool_cnt_gs <- lapply(1:3, function(i) list(matrix(0.0, max_raw_len, K_ages), matrix(0.0, max_raw_len, K_ages)))
        }
      }

      for (sy in seq_len(n_spec_years)) {
        is_ann <- spec_is_annual[sy]
        has_caal_sy <- do_caal && ((spec_caal_s_count[sy] > 0L) || (spec_caal_g_count[sy] > 0L))
        if (!is_ann && !need_pool_boot && !has_caal_sy) next

        cnt_y  <- matrix(0.0, nrow = max_raw_len, ncol = K_ages)
        cnt_yg <- lapply(1:3, function(i) matrix(0.0, nrow = max_raw_len, ncol = K_ages))
        if (use_sex) {
          cnt_ys  <- list(matrix(0.0, max_raw_len, K_ages), matrix(0.0, max_raw_len, K_ages))
          cnt_ygs <- lapply(1:3, function(i) list(matrix(0.0, max_raw_len, K_ages), matrix(0.0, max_raw_len, K_ages)))
        }

        ag_beg <- spec_yg_start[sy]
        ag_cnt <- spec_yg_count[sy]
        for (g_off in seq_len(ag_cnt)) {
          ag   <- ag_beg + g_off - 1L
          g_id <- ag_gear_id[ag]
          V_a  <- ag_v_count[ag]
          av_beg <- ag_v_start[ag]
          u_va <- if (V_a == 1L) 1L else as.integer(stats::rmultinom(1L, size = V_a, prob = rep.int(1.0 / V_a, V_a)))

          for (v in which(u_va > 0L)) {
            uva <- u_va[v]
            av <- av_beg + v - 1L
            H_va   <- av_h_count[av]
            ah_beg <- av_h_start[av]
            m_ha <- if (H_va == 1L) uva else as.integer(stats::rmultinom(1L, size = uva * H_va, prob = rep.int(1.0 / H_va, H_va)))

            for (h in which(m_ha > 0L)) {
              mha <- m_ha[h]
              ah <- ah_beg + h - 1L
              draw_n <- as.integer(mha * ah_tot[ah])
              p0 <- ah_ptr[ah] + 1L
              p1 <- ah_ptr[ah + 1L]
              rng <- p0:p1
              cnt_draw <- if (length(rng) == 1L) draw_n else as.integer(stats::rmultinom(1L, size = draw_n, prob = ao_prb[rng]))

              for (ci in which(cnt_draw > 0L)) {
                pos_o <- rng[ci]
                ll <- ao_len[pos_o]
                aa_i <- ao_age[pos_o]
                sx <- ao_sex[pos_o]
                cc <- cnt_draw[ci]
                cnt_y[ll, aa_i] <- cnt_y[ll, aa_i] + cc
                cnt_yg[[g_id]][ll, aa_i] <- cnt_yg[[g_id]][ll, aa_i] + cc
                if (use_sex && sx <= 2L) {
                  cnt_ys[[sx]][ll, aa_i] <- cnt_ys[[sx]][ll, aa_i] + cc
                  cnt_ygs[[g_id]][[sx]][ll, aa_i] <- cnt_ygs[[g_id]][[sx]][ll, aa_i] + cc
                }
              }
            }
          }
        }

        if (has_caal_sy) {
          bin_sum_mat <- function(m_raw) {
            out_m <- matrix(0.0, nrow = K_bins, ncol = K_ages)
            rs_m <- rowsum(m_raw, raw_to_bin, reorder = TRUE)
            out_m[as.integer(rownames(rs_m)), ] <- rs_m
            out_m
          }
          cb_y <- bin_sum_mat(cnt_y)
          cb_g <- lapply(1:3, function(gi) bin_sum_mat(cnt_yg[[gi]]))
          if (use_sex) {
            cb_ys  <- lapply(1:2, function(si) bin_sum_mat(cnt_ys[[si]]))
            cb_ygs <- lapply(1:3, function(gi) lapply(1:2, function(si) bin_sum_mat(cnt_ygs[[gi]][[si]])))
          }

          if (spec_caal_s_count[sy] > 0L) {
            cs_rng <- spec_caal_s_start[sy]:(spec_caal_s_start[sy] + spec_caal_s_count[sy] - 1L)
            for (idx in cs_rng) {
              out_i <- caal_s_mv_out[idx]
              sx_i  <- caal_s_mv_sex[idx]
              kb_i  <- caal_s_mv_bin[idx]
              v_row <- if (!use_sex || sx_i <= 0L) {
                cb_y[kb_i, ]
              } else if (sx_i <= 2L) {
                cb_ys[[sx_i]][kb_i, ]
              } else {
                pmax(0.0, cb_y[kb_i, ] - cb_ys[[1L]][kb_i, ] - cb_ys[[2L]][kb_i, ])
              }
              rs <- sum(v_row)
              if (rs > 0) boot_caal_s[[out_i]][, b] <- v_row / rs
            }
          }

          if (spec_caal_g_count[sy] > 0L) {
            cg_rng <- spec_caal_g_start[sy]:(spec_caal_g_start[sy] + spec_caal_g_count[sy] - 1L)
            for (idx in cg_rng) {
              out_i <- caal_g_mv_out[idx]
              gr_i  <- caal_g_mv_gear[idx]
              sx_i  <- caal_g_mv_sex[idx]
              kb_i  <- caal_g_mv_bin[idx]
              v_row <- if (!use_sex || sx_i <= 0L) {
                cb_g[[gr_i]][kb_i, ]
              } else if (sx_i <= 2L) {
                cb_ygs[[gr_i]][[sx_i]][kb_i, ]
              } else {
                pmax(0.0, cb_g[[gr_i]][kb_i, ] - cb_ygs[[gr_i]][[1L]][kb_i, ] - cb_ygs[[gr_i]][[2L]][kb_i, ])
              }
              rs <- sum(v_row)
              if (rs > 0) boot_caal_g[[out_i]][, b] <- v_row / rs
            }
          }
        }

        if (need_pool_boot) {
          pool_cnt_all <- pool_cnt_all + cnt_y
          for (g_i in 1:3) pool_cnt_g[[g_i]] <- pool_cnt_g[[g_i]] + cnt_yg[[g_i]]
          if (use_sex) {
            pool_cnt_s[[1L]] <- pool_cnt_s[[1L]] + cnt_ys[[1L]]
            pool_cnt_s[[2L]] <- pool_cnt_s[[2L]] + cnt_ys[[2L]]
            for (g_i in 1:3) {
              pool_cnt_gs[[g_i]][[1L]] <- pool_cnt_gs[[g_i]][[1L]] + cnt_ygs[[g_i]][[1L]]
              pool_cnt_gs[[g_i]][[2L]] <- pool_cnt_gs[[g_i]][[2L]] + cnt_ygs[[g_i]][[2L]]
            }
          }
        }

        if (!is_ann) next
        yi_lf <- spec_lf_yi[sy]
        af_yi <- spec_af_yi[sy]
        if (yi_lf <= 0L || af_yi <= 0L) next

        cnt_yc <- rowsum(cnt_y, l_to_coarse, reorder = TRUE)
        if (nrow(cnt_yc) < n_coarse) {
          full_yc <- matrix(0.0, nrow = n_coarse, ncol = K_ages)
          full_yc[as.integer(rownames(cnt_yc)), ] <- cnt_yc
          cnt_yc <- full_yc
        }
        prob_yc_exp <- norm_alk_with_fallback(cnt_yc, NULL)[l_to_coarse, , drop = FALSE]
        prob_y <- norm_alk_with_fallback(cnt_y, prob_yc_exp)

        if (!use_sex) {
          boot_ay[[af_yi]][, b] <- project_forward_alk_vec(y_raw_mat[, yi_lf], max_raw_len, FALSE, prob_y)
          prob_ys1 <- NULL; prob_ys2 <- NULL
        } else {
          prob_ys1 <- norm_alk_with_fallback(cnt_ys[[1L]], prob_y)
          prob_ys2 <- norm_alk_with_fallback(cnt_ys[[2L]], prob_y)
          boot_ay[[af_yi]][, b] <- project_forward_alk_vec(y_raw_mat[, yi_lf], max_raw_len, TRUE, prob_y, prob_ys1, prob_ys2)
        }

        if (do_claa && afy_claa_s_count[af_yi] > 0L) {
          st_rng <- afy_claa_s_start[af_yi]:(afy_claa_s_start[af_yi] + afy_claa_s_count[af_yi] - 1L)
          boot_claa_s <- project_claa_slices_r(
            y_raw_mat[, yi_lf], max_raw_len, K_bins, K_ages, use_sex, raw_to_bin, FALSE,
            prob_base = prob_y, prob_s1 = prob_ys1, prob_s2 = prob_ys2,
            sl_out = claa_s_out[st_rng], sl_sex = claa_s_sex[st_rng], sl_age = claa_s_age[st_rng],
            boot_claa = boot_claa_s, b_col = b
          )
        }

        afg_cnt <- spec_afg_count[sy]
        if (afg_cnt > 0L) {
          afg_beg <- spec_afg_start[sy]
          for (k in seq_len(afg_cnt)) {
            idx_m  <- afg_beg + k - 1L
            out_gi <- afg_ann_out_idx[idx_m]
            g_id   <- afg_ann_gear_id[idx_m]
            lf_gi  <- afg_ann_lf_gi[idx_m]
            if (lf_gi <= 0L || out_gi <= 0L) next

            pg_base <- if (alk_by_gear) norm_alk_with_fallback(cnt_yg[[g_id]], prob_y) else prob_y
            if (!use_sex) {
              boot_ayg[[out_gi]][, b] <- project_forward_alk_vec(yg_raw_mat[, lf_gi], max_raw_len, FALSE, pg_base)
              pg1 <- NULL; pg2 <- NULL
            } else {
              if (alk_by_gear) {
                fb1 <- norm_alk_with_fallback(cnt_yg[[g_id]], prob_ys1)
                fb2 <- norm_alk_with_fallback(cnt_yg[[g_id]], prob_ys2)
                pg1 <- norm_alk_with_fallback(cnt_ygs[[g_id]][[1L]], fb1)
                pg2 <- norm_alk_with_fallback(cnt_ygs[[g_id]][[2L]], fb2)
              } else {
                pg1 <- prob_ys1
                pg2 <- prob_ys2
              }
              boot_ayg[[out_gi]][, b] <- project_forward_alk_vec(yg_raw_mat[, lf_gi], max_raw_len, TRUE, pg_base, pg1, pg2)
            }
            if (do_claa && afg_claa_g_count[out_gi] > 0L) {
              stg_rng <- afg_claa_g_start[out_gi]:(afg_claa_g_start[out_gi] + afg_claa_g_count[out_gi] - 1L)
              boot_claa_g <- project_claa_slices_r(
                yg_raw_mat[, lf_gi], max_raw_len, K_bins, K_ages, use_sex, raw_to_bin, FALSE,
                prob_base = pg_base, prob_s1 = pg1, prob_s2 = pg2,
                sl_out = claa_g_out[stg_rng], sl_sex = claa_g_sex[stg_rng], sl_age = claa_g_age[stg_rng],
                boot_claa = boot_claa_g, b_col = b
              )
            }
          }
        }
      }

      if (need_pool_boot && sum(pool_cnt_all) > 0) {
        if (alk_borrow_code == 1L) {
          pool_cnt_yc <- rowsum(pool_cnt_all, l_to_coarse, reorder = TRUE)
          if (nrow(pool_cnt_yc) < n_coarse) {
            full_pyc <- matrix(0.0, nrow = n_coarse, ncol = K_ages)
            full_pyc[as.integer(rownames(pool_cnt_yc)), ] <- pool_cnt_yc
            pool_cnt_yc <- full_pyc
          }
          p_pool_yc  <- norm_alk_coarse_nearest(pool_cnt_yc)[l_to_coarse, , drop = FALSE]
          p_pool_all <- norm_alk_with_fallback(pool_cnt_all, p_pool_yc)
          if (use_sex) {
            p_pool_s1 <- norm_alk_with_fallback(pool_cnt_s[[1L]], p_pool_all)
            p_pool_s2 <- norm_alk_with_fallback(pool_cnt_s[[2L]], p_pool_all)
          }

          for (bi in seq_len(n_borrow_years)) {
            af_yi <- bor_af_yi[bi]
            yi_lf <- bor_lf_yi[bi]
            if (yi_lf > 0L && af_yi > 0L) {
              boot_ay[[af_yi]][, b] <- project_forward_alk_vec(
                y_raw_mat[, yi_lf], max_raw_len, use_sex, p_pool_all,
                if (use_sex) p_pool_s1 else NULL, if (use_sex) p_pool_s2 else NULL
              )
              if (do_claa && afy_claa_s_count[af_yi] > 0L) {
                st_rng <- afy_claa_s_start[af_yi]:(afy_claa_s_start[af_yi] + afy_claa_s_count[af_yi] - 1L)
                boot_claa_s <- project_claa_slices_r(
                  y_raw_mat[, yi_lf], max_raw_len, K_bins, K_ages, use_sex, raw_to_bin, FALSE,
                  prob_base = p_pool_all, prob_s1 = if (use_sex) p_pool_s1 else NULL, prob_s2 = if (use_sex) p_pool_s2 else NULL,
                  sl_out = claa_s_out[st_rng], sl_sex = claa_s_sex[st_rng], sl_age = claa_s_age[st_rng],
                  boot_claa = boot_claa_s, b_col = b
                )
              }
            }
          }
          if (n_bor_afg > 0L) {
            for (k in seq_len(n_bor_afg)) {
              out_gi <- afg_bor_out_idx[k]
              g_id   <- afg_bor_gear_id[k]
              lf_gi  <- afg_bor_lf_gi[k]
              if (lf_gi <= 0L || out_gi <= 0L) next
              pg_base <- if (alk_by_gear) norm_alk_with_fallback(pool_cnt_g[[g_id]], p_pool_all) else p_pool_all
              if (!use_sex) {
                boot_ayg[[out_gi]][, b] <- project_forward_alk_vec(yg_raw_mat[, lf_gi], max_raw_len, FALSE, pg_base)
                pg1 <- NULL; pg2 <- NULL
              } else {
                if (alk_by_gear) {
                  fb1 <- norm_alk_with_fallback(pool_cnt_g[[g_id]], p_pool_s1)
                  fb2 <- norm_alk_with_fallback(pool_cnt_g[[g_id]], p_pool_s2)
                  pg1 <- norm_alk_with_fallback(pool_cnt_gs[[g_id]][[1L]], fb1)
                  pg2 <- norm_alk_with_fallback(pool_cnt_gs[[g_id]][[2L]], fb2)
                } else {
                  pg1 <- p_pool_s1
                  pg2 <- p_pool_s2
                }
                boot_ayg[[out_gi]][, b] <- project_forward_alk_vec(yg_raw_mat[, lf_gi], max_raw_len, TRUE, pg_base, pg1, pg2)
              }
              if (do_claa && afg_claa_g_count[out_gi] > 0L) {
                stg_rng <- afg_claa_g_start[out_gi]:(afg_claa_g_start[out_gi] + afg_claa_g_count[out_gi] - 1L)
                boot_claa_g <- project_claa_slices_r(
                  yg_raw_mat[, lf_gi], max_raw_len, K_bins, K_ages, use_sex, raw_to_bin, FALSE,
                  prob_base = pg_base, prob_s1 = pg1, prob_s2 = pg2,
                  sl_out = claa_g_out[stg_rng], sl_sex = claa_g_sex[stg_rng], sl_age = claa_g_age[stg_rng],
                  boot_claa = boot_claa_g, b_col = b
                )
              }
            }
          }
        } else if (alk_borrow_code == 2L) {
          G_all_b <- counts_to_ialk_G(pool_cnt_all, S_kern_boot, fallback_G = NULL, min_col_n = 1L)
          G_s_b <- if (use_sex) {
            list(
              counts_to_ialk_G(pool_cnt_s[[1L]], S_kern_boot, G_all_b, 5L),
              counts_to_ialk_G(pool_cnt_s[[2L]], S_kern_boot, G_all_b, 5L)
            )
          } else NULL

          for (bi in seq_len(n_borrow_years)) {
            af_yi <- bor_af_yi[bi]
            yi_lf <- bor_lf_yi[bi]
            if (yi_lf > 0L && af_yi > 0L) {
              out_pi_y <- deconvolve_ialk_vec(
                y_raw_mat[, yi_lf], max_raw_len, use_sex, G_all_b, G_s_b,
                max_iter = ialk_max_iter, tol = ialk_tol
              )
              boot_ay[[af_yi]][, b] <- out_pi_y
              if (do_claa && afy_claa_s_count[af_yi] > 0L) {
                st_rng <- afy_claa_s_start[af_yi]:(afy_claa_s_start[af_yi] + afy_claa_s_count[af_yi] - 1L)
                boot_claa_s <- project_claa_slices_r(
                  y_raw_mat[, yi_lf], max_raw_len, K_bins, K_ages, use_sex, raw_to_bin, TRUE,
                  G_base = G_all_b, G_s_list = G_s_b, pi_age = out_pi_y,
                  sl_out = claa_s_out[st_rng], sl_sex = claa_s_sex[st_rng], sl_age = claa_s_age[st_rng],
                  boot_claa = boot_claa_s, b_col = b
                )
              }
            }
          }
          if (n_bor_afg > 0L) {
            for (k in seq_len(n_bor_afg)) {
              out_gi <- afg_bor_out_idx[k]
              g_id   <- afg_bor_gear_id[k]
              lf_gi  <- afg_bor_lf_gi[k]
              if (lf_gi <= 0L || out_gi <= 0L) next
              Gg_b <- if (alk_by_gear) counts_to_ialk_G(pool_cnt_g[[g_id]], S_kern_boot, G_all_b, 5L) else G_all_b
              Ggs_b <- if (use_sex) {
                if (alk_by_gear) {
                  list(
                    counts_to_ialk_G(pool_cnt_gs[[g_id]][[1L]], S_kern_boot, Gg_b, 5L),
                    counts_to_ialk_G(pool_cnt_gs[[g_id]][[2L]], S_kern_boot, Gg_b, 5L)
                  )
                } else G_s_b
              } else NULL
              out_pi_g <- deconvolve_ialk_vec(
                yg_raw_mat[, lf_gi], max_raw_len, use_sex, Gg_b, Ggs_b,
                max_iter = ialk_max_iter, tol = ialk_tol
              )
              boot_ayg[[out_gi]][, b] <- out_pi_g
              if (do_claa && afg_claa_g_count[out_gi] > 0L) {
                stg_rng <- afg_claa_g_start[out_gi]:(afg_claa_g_start[out_gi] + afg_claa_g_count[out_gi] - 1L)
                boot_claa_g <- project_claa_slices_r(
                  yg_raw_mat[, lf_gi], max_raw_len, K_bins, K_ages, use_sex, raw_to_bin, TRUE,
                  G_base = Gg_b, G_s_list = Ggs_b, pi_age = out_pi_g,
                  sl_out = claa_g_out[stg_rng], sl_sex = claa_g_sex[stg_rng], sl_age = claa_g_age[stg_rng],
                  boot_claa = boot_claa_g, b_col = b
                )
              }
            }
          }
        }
      }

      if (do_caal) {
        for (k in seq_along(caal_s_v1_out)) {
          out_i <- caal_s_v1_out[k]
          ph <- caal_s_v1_phat[((k - 1L) * K_ages + 1L):(k * K_ages)]
          boot_caal_s[[out_i]][, b] <- draw_dm_full_vec_r(caal_s_v1_nsamp[k], ph, caal_s_v1_deff[k])
        }
        for (k in seq_along(caal_g_v1_out)) {
          out_i <- caal_g_v1_out[k]
          ph <- caal_g_v1_phat[((k - 1L) * K_ages + 1L):(k * K_ages)]
          boot_caal_g[[out_i]][, b] <- draw_dm_full_vec_r(caal_g_v1_nsamp[k], ph, caal_g_v1_deff[k])
        }
      }
    }
  }

  list(boot_y, boot_yg, boot_ay, boot_ayg, boot_caal_s, boot_caal_g, boot_claa_s, boot_claa_g)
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
  alk_borrow = "none",
  min_ages = 1L,
  ialk_smooth_sd = 1.5,
  ialk_max_iter = 200L,
  ialk_tol = 1e-7,
  conditional = "none",
  CAAL1 = NULL,
  CAAL1.1 = NULL,
  CLAA1 = NULL,
  CLAA1.1 = NULL,
  boot_n = 500L,
  boot_seed = NULL,
  default_deff = 3.0
) {
  if (!is.null(boot_seed)) set.seed(as.integer(boot_seed))
  B <- as.integer(boot_n)
  use_sex <- isTRUE(SEX)
  sexs <- c("1", "2", "3")
  gear_levels <- c("POT", "TRW", "HAL")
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

  alk_borrow_mode <- normalize_alk_borrow(alk_borrow)
  cond_mode <- normalize_conditional(conditional)
  do_caal <- cond_mode %in% c("caal", "both") && !is.null(CAAL1) && nrow(CAAL1) > 0L
  do_claa <- cond_mode %in% c("claa", "both") && !is.null(CLAA1) && nrow(CLAA1) > 0L
  has_af  <- !is.null(AF1) && nrow(AF1) > 0L
  has_age_boot <- isTRUE(AGE) && !is.null(ages) && nrow(ages) > 0L && (has_af || do_caal || do_claa)

  max_raw_len <- as.integer(ceiling(max(c(yk$LENGTH, if (!is.null(ages) && nrow(ages) > 0L) ages$LENGTH else 1))))
  if (has_age_boot) {
    yk[, RAW_LEN_INT := pmax(1L, pmin(max_raw_len, as.integer(round(LENGTH))))]
    n_raw_cells <- if (!use_sex) max_raw_len else 3L * max_raw_len
    if (!use_sex) {
      yk[, RAW_CELL_ID := RAW_LEN_INT]
    } else {
      yk[, RAW_CELL_ID := (match(SEX, sexs) - 1L) * max_raw_len + RAW_LEN_INT]
    }
  } else {
    n_raw_cells <- 0L
  }

  deff_hier <- estimate_borrowed_deff_hierarchy(yk, cell_col = "CELL_ID", default_deff = default_deff)

  yk[, STRATUM_KEY := paste(YEAR, AREA2, GEAR, MONTH, sep = "_")]
  strata_meta <- unique(
    yk[, .(STRATUM_KEY, YEAR, AREA2, GEAR, MONTH, YAGM_TONS, YAGM_TNUM, YAGM_NHAUL, YAGM_NVESSEL)],
    by = "STRATUM_KEY"
  )
  data.table::setorder(strata_meta, YEAR, GEAR, AREA2, MONTH)
  strata_meta[, S_IDX := .I]
  strata_meta[, DEFF_BORROW := lookup_stratum_deff(strata_meta, deff_hier, default_deff = default_deff)]
  n_strata <- nrow(strata_meta)

  yk <- merge(yk, strata_meta[, .(STRATUM_KEY, S_IDX)], by = "STRATUM_KEY")

  hauls_dt <- unique(
    yk[, .(S_IDX, YEAR, GEAR, VESSEL_UID, HAUL_UID, YAGMH_STONS, YAGMH_SNUM, YAGMH_SFREQ)],
    by = c("S_IDX", "HAUL_UID")
  )
  data.table::setorder(hauls_dt, S_IDX, VESSEL_UID, HAUL_UID)
  hauls_dt[, H_IDX := .I]
  n_total_hauls <- nrow(hauls_dt)

  ves_dt <- hauls_dt[, .(H_START = min(H_IDX) - 1L, H_COUNT = .N), by = .(S_IDX, VESSEL_UID)]
  ves_dt[, V_IDX := .I]
  str_v_dt <- ves_dt[, .(V_START = min(V_IDX) - 1L, V_COUNT = .N), by = .(S_IDX)]
  data.table::setorder(str_v_dt, S_IDX)

  yk <- merge(yk, hauls_dt[, .(S_IDX, HAUL_UID, H_IDX)], by = c("S_IDX", "HAUL_UID"))

  if (!has_age_boot) {
    hc_dt <- yk[, .(F = sum(SUM_FREQUENCY)), by = .(H_IDX, CELL_ID)]
    data.table::setorder(hc_dt, H_IDX, CELL_ID)
    hc_dt[, PRB := F / sum(F), by = .(H_IDX)]
    h_raw_0 <- integer(0)
  } else {
    hc_dt <- yk[, .(F = sum(SUM_FREQUENCY)), by = .(H_IDX, CELL_ID, RAW_CELL_ID)]
    data.table::setorder(hc_dt, H_IDX, CELL_ID, RAW_CELL_ID)
    hc_dt[, PRB := F / sum(F), by = .(H_IDX)]
    h_raw_0 <- as.integer(hc_dt$RAW_CELL_ID - 1L)
  }
  h_counts <- tabulate(hc_dt$H_IDX, nbins = n_total_hauls)
  h_ptr_0  <- as.integer(c(0L, cumsum(h_counts)))
  h_cell_0 <- as.integer(hc_dt$CELL_ID - 1L)
  h_prb_v  <- as.double(hc_dt$PRB)

  years_vec <- sort(unique(strata_meta$YEAR))
  n_years <- length(years_vec)
  s_year_idx_0 <- as.integer(match(strata_meta$YEAR, years_vec) - 1L)

  yg_meta <- unique(strata_meta[, .(YEAR, GEAR)])
  data.table::setorder(yg_meta, YEAR, GEAR)
  yg_meta[, YG_IDX := .I]
  n_yg <- nrow(yg_meta)
  strata_meta <- merge(strata_meta, yg_meta, by = c("YEAR", "GEAR"), sort = FALSE)
  data.table::setorder(strata_meta, S_IDX)
  s_yg_idx_0 <- as.integer(strata_meta$YG_IDX - 1L)

  age_args <- NULL
  if (has_age_boot) {
    age_vec <- seq.int(as.integer(min_age), as.integer(max_age))
    K_ages <- length(age_vec)
    n_age_cells <- if (!use_sex) K_ages else 3L * K_ages
    bw <- max(1L, as.integer(alk_bin_fallback_cm))
    l_to_coarse <- as.integer(floor(seq_len(max_raw_len) / bw)) + 1L
    n_coarse <- max(l_to_coarse)
    alk_borrow_code <- match(alk_borrow_mode, c("none", "pool", "ialk")) - 1L
    S_kern_boot <- if (alk_borrow_code == 2L) make_ialk_smoother(max_raw_len, ialk_smooth_sd) else numeric(0)

    ages_idx_dt <- data.table::copy(ages)
    if (!"VESSEL_UID" %in% names(ages_idx_dt)) ages_idx_dt[, VESSEL_UID := HAUL_UID]
    ages_idx_dt[, `:=`(
      GEAR_ID = match(GEAR, gear_levels) - 1L,
      LEN_INT = pmax(1L, pmin(max_raw_len, as.integer(round(LENGTH)))),
      SEX_INT = match(SEX, sexs),
      AGE_INT = match(AGE_BIN, age_vec)
    )]
    ages_idx_dt <- ages_idx_dt[!is.na(AGE_INT) & !is.na(SEX_INT) & !is.na(GEAR_ID)]

    af_years <- if (has_af) sort(unique(AF1$YEAR)) else integer(0)
    annual_af_years <- if (has_af && "ALK_METHOD" %in% names(AF1)) {
      sort(unique(AF1[ALK_METHOD == "annual", YEAR]))
    } else {
      af_years
    }
    borrow_af_years <- setdiff(af_years, annual_af_years)

    if (!is.null(AF1.1) && nrow(AF1.1) > 0L) {
      af_yg_meta <- unique(AF1.1[, .(YEAR, GEAR)])
      data.table::setorder(af_yg_meta, YEAR, GEAR)
      af_yg_keys <- paste(af_yg_meta$YEAR, af_yg_meta$GEAR, sep = "_")
    } else {
      af_yg_meta <- data.table::data.table(YEAR = integer(0), GEAR = character(0))
      af_yg_keys <- character(0)
    }

    ao_dt <- ages_idx_dt[, .(CNT = .N), by = .(YEAR, GEAR_ID, VESSEL_UID, HAUL_UID, LEN_INT, SEX_INT, AGE_INT)]
    data.table::setorder(ao_dt, YEAR, GEAR_ID, VESSEL_UID, HAUL_UID, LEN_INT, SEX_INT, AGE_INT)

    ah_meta <- unique(ao_dt[, .(YEAR, GEAR_ID, VESSEL_UID, HAUL_UID)])
    ah_meta[, AH_IDX := .I]
    n_age_hauls <- nrow(ah_meta)

    ao_dt <- merge(ao_dt, ah_meta, by = c("YEAR", "GEAR_ID", "VESSEL_UID", "HAUL_UID"), sort = FALSE)
    data.table::setorder(ao_dt, AH_IDX, LEN_INT, SEX_INT, AGE_INT)
    ah_tot_dt <- ao_dt[, .(CNT = sum(CNT)), by = .(AH_IDX)]
    data.table::setorder(ah_tot_dt, AH_IDX)
    ao_dt[, PRB := CNT / sum(CNT), by = .(AH_IDX)]
    ah_counts <- tabulate(ao_dt$AH_IDX, nbins = n_age_hauls)
    ah_ptr_0  <- as.integer(c(0L, cumsum(ah_counts)))

    av_meta <- ah_meta[, .(H_START = min(AH_IDX) - 1L, H_COUNT = .N), by = .(YEAR, GEAR_ID, VESSEL_UID)]
    av_meta[, AV_IDX := .I]
    ag_meta <- av_meta[, .(V_START = min(AV_IDX) - 1L, V_COUNT = .N), by = .(YEAR, GEAR_ID)]
    ag_meta[, AG_IDX := .I]
    sy_meta <- ag_meta[, .(V_START = min(AG_IDX) - 1L, V_COUNT = .N), by = .(YEAR)]
    data.table::setorder(sy_meta, YEAR)
    sy_meta[, SY_IDX := .I]

    spec_years <- sy_meta$YEAR
    n_spec_years <- length(spec_years)
    spec_is_annual <- as.integer(spec_years %in% annual_af_years)
    spec_lf_yi <- as.integer(ifelse(is.na(match(spec_years, years_vec)), -1L, match(spec_years, years_vec) - 1L))
    spec_af_yi <- as.integer(ifelse(is.na(match(spec_years, af_years)),  -1L, match(spec_years, af_years)  - 1L))

    ann_afg_rows <- which(af_yg_meta$YEAR %in% annual_af_years)
    spec_afg_start <- integer(n_spec_years)
    spec_afg_count <- integer(n_spec_years)
    afg_ann_out_idx <- integer(0)
    afg_ann_gear_id <- integer(0)
    afg_ann_lf_gi   <- integer(0)
    if (length(ann_afg_rows) > 0L) {
      ann_sub <- data.table::copy(af_yg_meta[ann_afg_rows])
      ann_sub[, `:=`(
        OUT_IDX = ann_afg_rows - 1L,
        GEAR_ID = match(GEAR, gear_levels) - 1L,
        SY_POS  = match(YEAR, spec_years)
      )]
      ann_sub <- merge(ann_sub, yg_meta[, .(YEAR, GEAR, YG_IDX)], by = c("YEAR", "GEAR"), all.x = TRUE, sort = FALSE)
      ann_sub[, LF_GI := ifelse(is.na(YG_IDX), -1L, YG_IDX - 1L)]
      ann_sub <- ann_sub[!is.na(SY_POS)]
      data.table::setorder(ann_sub, SY_POS, OUT_IDX)
      if (nrow(ann_sub) > 0L) {
        afg_ann_out_idx <- as.integer(ann_sub$OUT_IDX)
        afg_ann_gear_id <- as.integer(ann_sub$GEAR_ID)
        afg_ann_lf_gi   <- as.integer(ann_sub$LF_GI)
        cnt_sy <- tabulate(ann_sub$SY_POS, nbins = n_spec_years)
        spec_afg_count <- as.integer(cnt_sy)
        spec_afg_start <- as.integer(c(0L, cumsum(cnt_sy))[seq_len(n_spec_years)])
      }
    }

    bor_af_yi <- if (length(borrow_af_years) > 0L) as.integer(match(borrow_af_years, af_years) - 1L) else integer(0)
    bor_lf_yi <- if (length(borrow_af_years) > 0L) {
      m_b <- match(borrow_af_years, years_vec)
      as.integer(ifelse(is.na(m_b), -1L, m_b - 1L))
    } else integer(0)

    bor_afg_rows <- which(af_yg_meta$YEAR %in% borrow_af_years)
    if (length(bor_afg_rows) > 0L) {
      bor_sub <- data.table::copy(af_yg_meta[bor_afg_rows])
      bor_sub[, `:=`(
        OUT_IDX = bor_afg_rows - 1L,
        GEAR_ID = match(GEAR, gear_levels) - 1L
      )]
      bor_sub <- merge(bor_sub, yg_meta[, .(YEAR, GEAR, YG_IDX)], by = c("YEAR", "GEAR"), all.x = TRUE, sort = FALSE)
      data.table::setorder(bor_sub, OUT_IDX)
      afg_bor_out_idx <- as.integer(bor_sub$OUT_IDX)
      afg_bor_gear_id <- as.integer(bor_sub$GEAR_ID)
      afg_bor_lf_gi   <- as.integer(ifelse(is.na(bor_sub$YG_IDX), -1L, bor_sub$YG_IDX - 1L))
    } else {
      afg_bor_out_idx <- integer(0)
      afg_bor_gear_id <- integer(0)
      afg_bor_lf_gi   <- integer(0)
    }

    # Optional CAAL & CLAA slice metadata for C & R bootstrap kernels
    raw_to_bin_0 <- as.integer(match(map_to_len_bins(seq_len(max_raw_len), target_bins), target_bins) - 1L)

    caal_s_meta <- NULL
    caal_g_meta <- NULL
    n_caal_s <- 0L
    spec_caal_s_start <- integer(n_spec_years)
    spec_caal_s_count <- integer(n_spec_years)
    caal_s_mv_out <- integer(0); caal_s_mv_sex <- integer(0); caal_s_mv_bin <- integer(0)
    caal_s_v1_out <- integer(0); caal_s_v1_nsamp <- integer(0)
    caal_s_v1_deff <- numeric(0); caal_s_v1_phat <- numeric(0)

    n_caal_g <- 0L
    spec_caal_g_start <- integer(n_spec_years)
    spec_caal_g_count <- integer(n_spec_years)
    caal_g_mv_out <- integer(0); caal_g_mv_gear <- integer(0); caal_g_mv_sex <- integer(0); caal_g_mv_bin <- integer(0)
    caal_g_v1_out <- integer(0); caal_g_v1_nsamp <- integer(0)
    caal_g_v1_deff <- numeric(0); caal_g_v1_phat <- numeric(0)

    if (do_caal) {
      caal_key_s <- if (!use_sex) c("YEAR", "LENGTH") else c("YEAR", "SEX", "LENGTH")
      caal_s_meta <- unique(CAAL1[, c(caal_key_s, "NSAMP_BIN", "NVESSEL_BIN", "DEFF_CAAL_BORROW"), with = FALSE])
      data.table::setorderv(caal_s_meta, caal_key_s)
      caal_s_meta[, `:=`(
        OUT_IDX = .I - 1L,
        SY_POS  = match(YEAR, spec_years),
        SEX_0   = if (!use_sex) -1L else as.integer(match(SEX, sexs) - 1L),
        BIN_0   = as.integer(bin_map[as.character(LENGTH)] - 1L)
      )]
      n_caal_s <- nrow(caal_s_meta)

      mv_s <- caal_s_meta[NVESSEL_BIN >= 2L & !is.na(SY_POS)]
      data.table::setorder(mv_s, SY_POS, OUT_IDX)
      if (nrow(mv_s) > 0L) {
        caal_s_mv_out <- as.integer(mv_s$OUT_IDX)
        caal_s_mv_sex <- as.integer(mv_s$SEX_0)
        caal_s_mv_bin <- as.integer(mv_s$BIN_0)
        cnt_cs <- tabulate(mv_s$SY_POS, nbins = n_spec_years)
        spec_caal_s_count <- as.integer(cnt_cs)
        spec_caal_s_start <- as.integer(c(0L, cumsum(cnt_cs))[seq_len(n_spec_years)])
      }

      v1_s <- caal_s_meta[NVESSEL_BIN < 2L]
      data.table::setorder(v1_s, OUT_IDX)
      if (nrow(v1_s) > 0L) {
        caal_s_v1_out   <- as.integer(v1_s$OUT_IDX)
        caal_s_v1_nsamp <- as.integer(v1_s$NSAMP_BIN)
        caal_s_v1_deff  <- as.double(v1_s$DEFF_CAAL_BORROW)
        v1_s_join <- merge(
          v1_s[, c(caal_key_s, "OUT_IDX"), with = FALSE],
          CAAL1[, c(caal_key_s, "AGE", "FREQ"), with = FALSE],
          by = caal_key_s, sort = FALSE
        )
        data.table::setorder(v1_s_join, OUT_IDX, AGE)
        caal_s_v1_phat <- as.double(v1_s_join$FREQ)
      }

      if (!is.null(CAAL1.1) && nrow(CAAL1.1) > 0L) {
        caal_key_g <- if (!use_sex) c("YEAR", "GEAR", "LENGTH") else c("YEAR", "GEAR", "SEX", "LENGTH")
        caal_g_meta <- unique(CAAL1.1[, c(caal_key_g, "NSAMP_BIN", "NVESSEL_BIN", "DEFF_CAAL_BORROW"), with = FALSE])
        data.table::setorderv(caal_g_meta, caal_key_g)
        caal_g_meta[, `:=`(
          OUT_IDX = .I - 1L,
          SY_POS  = match(YEAR, spec_years),
          GEAR_0  = as.integer(match(GEAR, gear_levels) - 1L),
          SEX_0   = if (!use_sex) -1L else as.integer(match(SEX, sexs) - 1L),
          BIN_0   = as.integer(bin_map[as.character(LENGTH)] - 1L)
        )]
        n_caal_g <- nrow(caal_g_meta)

        mv_g <- caal_g_meta[NVESSEL_BIN >= 2L & !is.na(SY_POS)]
        data.table::setorder(mv_g, SY_POS, OUT_IDX)
        if (nrow(mv_g) > 0L) {
          caal_g_mv_out  <- as.integer(mv_g$OUT_IDX)
          caal_g_mv_gear <- as.integer(mv_g$GEAR_0)
          caal_g_mv_sex  <- as.integer(mv_g$SEX_0)
          caal_g_mv_bin  <- as.integer(mv_g$BIN_0)
          cnt_cg <- tabulate(mv_g$SY_POS, nbins = n_spec_years)
          spec_caal_g_count <- as.integer(cnt_cg)
          spec_caal_g_start <- as.integer(c(0L, cumsum(cnt_cg))[seq_len(n_spec_years)])
        }

        v1_g <- caal_g_meta[NVESSEL_BIN < 2L]
        data.table::setorder(v1_g, OUT_IDX)
        if (nrow(v1_g) > 0L) {
          caal_g_v1_out   <- as.integer(v1_g$OUT_IDX)
          caal_g_v1_nsamp <- as.integer(v1_g$NSAMP_BIN)
          caal_g_v1_deff  <- as.double(v1_g$DEFF_CAAL_BORROW)
          v1_g_join <- merge(
            v1_g[, c(caal_key_g, "OUT_IDX"), with = FALSE],
            CAAL1.1[, c(caal_key_g, "AGE", "FREQ"), with = FALSE],
            by = caal_key_g, sort = FALSE
          )
          data.table::setorder(v1_g_join, OUT_IDX, AGE)
          caal_g_v1_phat <- as.double(v1_g_join$FREQ)
        }
      }
    }

    claa_s_meta <- NULL
    claa_g_meta <- NULL
    n_claa_s <- 0L
    afy_claa_s_start <- integer(length(af_years))
    afy_claa_s_count <- integer(length(af_years))
    claa_s_out <- integer(0); claa_s_sex <- integer(0); claa_s_age <- integer(0)

    n_claa_g <- 0L
    afg_claa_g_start <- integer(nrow(af_yg_meta))
    afg_claa_g_count <- integer(nrow(af_yg_meta))
    claa_g_out <- integer(0); claa_g_sex <- integer(0); claa_g_age <- integer(0)

    if (do_claa && length(af_years) > 0L) {
      claa_key_s <- if (!use_sex) c("YEAR", "AGE") else c("YEAR", "SEX", "AGE")
      claa_s_meta <- unique(CLAA1[, c(claa_key_s, "NSAMP_AGE_CLASS"), with = FALSE])
      data.table::setorderv(claa_s_meta, claa_key_s)
      claa_s_meta[, `:=`(
        OUT_IDX = .I - 1L,
        AFY_POS = match(YEAR, af_years),
        SEX_0   = if (!use_sex) -1L else as.integer(match(SEX, sexs) - 1L),
        AGE_0   = as.integer(match(AGE, age_vec) - 1L)
      )]
      n_claa_s <- nrow(claa_s_meta)
      ls_ok <- claa_s_meta[!is.na(AFY_POS)]
      data.table::setorder(ls_ok, AFY_POS, OUT_IDX)
      if (nrow(ls_ok) > 0L) {
        claa_s_out <- as.integer(ls_ok$OUT_IDX)
        claa_s_sex <- as.integer(ls_ok$SEX_0)
        claa_s_age <- as.integer(ls_ok$AGE_0)
        cnt_ls <- tabulate(ls_ok$AFY_POS, nbins = length(af_years))
        afy_claa_s_count <- as.integer(cnt_ls)
        afy_claa_s_start <- as.integer(c(0L, cumsum(cnt_ls))[seq_along(af_years)])
      }

      if (!is.null(CLAA1.1) && nrow(CLAA1.1) > 0L && nrow(af_yg_meta) > 0L) {
        claa_key_g <- if (!use_sex) c("YEAR", "GEAR", "AGE") else c("YEAR", "GEAR", "SEX", "AGE")
        claa_g_meta <- unique(CLAA1.1[, c(claa_key_g, "NSAMP_AGE_CLASS"), with = FALSE])
        data.table::setorderv(claa_g_meta, claa_key_g)
        af_yg_idx_dt <- data.table::copy(af_yg_meta)
        af_yg_idx_dt[, AFG_POS := .I]
        claa_g_meta[, `:=`(
          OUT_IDX = .I - 1L,
          SEX_0   = if (!use_sex) -1L else as.integer(match(SEX, sexs) - 1L),
          AGE_0   = as.integer(match(AGE, age_vec) - 1L)
        )]
        claa_g_meta <- merge(claa_g_meta, af_yg_idx_dt, by = c("YEAR", "GEAR"), all.x = TRUE, sort = FALSE)
        data.table::setorder(claa_g_meta, OUT_IDX)
        n_claa_g <- nrow(claa_g_meta)
        lg_ok <- claa_g_meta[!is.na(AFG_POS)]
        data.table::setorder(lg_ok, AFG_POS, OUT_IDX)
        if (nrow(lg_ok) > 0L) {
          claa_g_out <- as.integer(lg_ok$OUT_IDX)
          claa_g_sex <- as.integer(lg_ok$SEX_0)
          claa_g_age <- as.integer(lg_ok$AGE_0)
          cnt_lg <- tabulate(lg_ok$AFG_POS, nbins = nrow(af_yg_meta))
          afg_claa_g_count <- as.integer(cnt_lg)
          afg_claa_g_start <- as.integer(c(0L, cumsum(cnt_lg))[seq_len(nrow(af_yg_meta))])
        }
      }
    }

    age_args <- list(
      as.integer(max_raw_len),
      as.integer(n_raw_cells),
      as.integer(K_ages),
      as.integer(n_age_cells),
      as.integer(n_coarse),
      as.integer(l_to_coarse - 1L),
      as.integer(isTRUE(alk_by_gear)),
      as.integer(alk_borrow_code),
      as.integer(ialk_max_iter),
      as.double(ialk_tol),
      as.double(S_kern_boot),
      as.integer(n_spec_years),
      as.integer(spec_is_annual),
      as.integer(spec_lf_yi),
      as.integer(spec_af_yi),
      as.integer(sy_meta$V_START),
      as.integer(sy_meta$V_COUNT),
      as.integer(ag_meta$GEAR_ID),
      as.integer(ag_meta$V_START),
      as.integer(ag_meta$V_COUNT),
      as.integer(av_meta$H_START),
      as.integer(av_meta$H_COUNT),
      as.integer(ah_tot_dt$CNT),
      as.integer(ah_ptr_0),
      as.integer(ao_dt$LEN_INT - 1L),
      as.integer(ao_dt$SEX_INT - 1L),
      as.integer(ao_dt$AGE_INT - 1L),
      as.double(ao_dt$PRB),
      as.integer(length(af_years)),
      as.integer(nrow(af_yg_meta)),
      as.integer(spec_afg_start),
      as.integer(spec_afg_count),
      as.integer(afg_ann_out_idx),
      as.integer(afg_ann_gear_id),
      as.integer(afg_ann_lf_gi),
      as.integer(length(borrow_af_years)),
      as.integer(bor_af_yi),
      as.integer(bor_lf_yi),
      as.integer(length(afg_bor_out_idx)),
      as.integer(afg_bor_out_idx),
      as.integer(afg_bor_gear_id),
      as.integer(afg_bor_lf_gi),
      as.integer(do_caal),
      as.integer(do_claa),
      as.integer(K_bins),
      raw_to_bin_0,
      as.integer(n_caal_s),
      as.integer(spec_caal_s_start),
      as.integer(spec_caal_s_count),
      as.integer(caal_s_mv_out),
      as.integer(caal_s_mv_sex),
      as.integer(caal_s_mv_bin),
      as.integer(caal_s_v1_out),
      as.integer(caal_s_v1_nsamp),
      as.double(caal_s_v1_deff),
      as.double(caal_s_v1_phat),
      as.integer(n_caal_g),
      as.integer(spec_caal_g_start),
      as.integer(spec_caal_g_count),
      as.integer(caal_g_mv_out),
      as.integer(caal_g_mv_gear),
      as.integer(caal_g_mv_sex),
      as.integer(caal_g_mv_bin),
      as.integer(caal_g_v1_out),
      as.integer(caal_g_v1_nsamp),
      as.double(caal_g_v1_deff),
      as.double(caal_g_v1_phat),
      as.integer(n_claa_s),
      as.integer(afy_claa_s_start),
      as.integer(afy_claa_s_count),
      as.integer(claa_s_out),
      as.integer(claa_s_sex),
      as.integer(claa_s_age),
      as.integer(n_claa_g),
      as.integer(afg_claa_g_start),
      as.integer(afg_claa_g_count),
      as.integer(claa_g_out),
      as.integer(claa_g_sex),
      as.integer(claa_g_age)
    )
  }

  c_args <- list(
    as.integer(B),
    as.integer(n_cells),
    as.integer(n_years),
    as.integer(n_yg),
    as.integer(n_strata),
    as.integer(use_sex),
    s_year_idx_0,
    s_yg_idx_0,
    as.double(strata_meta$YAGM_TONS),
    as.double(strata_meta$YAGM_TNUM),
    as.double(strata_meta$DEFF_BORROW),
    as.integer(str_v_dt$V_START),
    as.integer(str_v_dt$V_COUNT),
    as.integer(ves_dt$H_START),
    as.integer(ves_dt$H_COUNT),
    as.double(hauls_dt$YAGMH_SNUM),
    as.double(hauls_dt$YAGMH_STONS),
    as.integer(round(hauls_dt$YAGMH_SFREQ)),
    h_ptr_0,
    h_cell_0,
    h_raw_0,
    h_prb_v,
    as.integer(has_age_boot),
    age_args
  )

  res_boot <- if (has_c_bootstrap_kernel()) {
    if ("fmacomp" %in% names(getLoadedDLLs()) &&
        is.loaded("C_run_three_stage_bootstrap", PACKAGE = "fmacomp")) {
      .Call("C_run_three_stage_bootstrap", c_args, PACKAGE = "fmacomp")
    } else {
      .Call("C_run_three_stage_bootstrap", c_args)
    }
  } else {
    run_bootstrap_csr_r(c_args)
  }

  boot_y  <- res_boot[[1L]]
  boot_yg <- res_boot[[2L]]

  ## --- Populate BootESS, BootESS_VR, BootESS_MC_CV & Bin-Level Envelopes ---
  n_tbins     <- length(target_bins)
  iss_y_rows  <- vector("list", n_years)
  cell_y_rows <- vector("list", n_years)
  for (yi in seq_len(n_years)) {
    yr <- years_vec[yi]
    p_hat <- LF1[YEAR == yr]$FREQ
    iss <- calc_iss_from_replicates(p_hat, boot_y[[yi]])
    iss_y_rows[[yi]] <- data.table::data.table(
      YEAR = yr, BootESS_NEW = iss$iss_hm, BootESS_VR = iss$iss_vr, BootESS_MC_CV = iss$mc_cv
    )
    if (!use_sex) {
      cell_y_rows[[yi]] <- data.table::data.table(
        YEAR = yr, LENGTH = target_bins,
        BOOT_MEAN = iss$p_bar, BOOT_SD = iss$p_sd, CI_LO = iss$ci_lo, CI_HI = iss$ci_hi
      )
    } else {
      cell_y_rows[[yi]] <- data.table::data.table(
        YEAR = yr, SEX = rep(sexs, each = n_tbins), LENGTH = rep(target_bins, times = 3L),
        BOOT_MEAN = iss$p_bar, BOOT_SD = iss$p_sd, CI_LO = iss$ci_lo, CI_HI = iss$ci_hi
      )
    }
  }
  iss_y_dt  <- data.table::rbindlist(iss_y_rows)
  cell_y_dt <- data.table::rbindlist(cell_y_rows)

  LF1[iss_y_dt, on = "YEAR", `:=`(
    BootESS = i.BootESS_NEW, BootESS_VR = i.BootESS_VR, BootESS_MC_CV = i.BootESS_MC_CV
  )]
  lf_key_y <- if (!use_sex) c("YEAR", "LENGTH") else c("YEAR", "SEX", "LENGTH")
  LF1[cell_y_dt, on = lf_key_y, `:=`(
    BOOT_MEAN = i.BOOT_MEAN, BOOT_SD = i.BOOT_SD, CI_LO = i.CI_LO, CI_HI = i.CI_HI
  )]

  iss_yg_rows  <- vector("list", n_yg)
  cell_yg_rows <- vector("list", n_yg)
  for (gi in seq_len(n_yg)) {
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
    iss_yg_rows[[gi]] <- data.table::data.table(
      YEAR = yr, GEAR = gr, BootESS_NEW = iss$iss_hm, BootESS_VR = iss$iss_vr, BootESS_MC_CV = iss$mc_cv
    )
    if (!use_sex) {
      cell_yg_rows[[gi]] <- data.table::data.table(
        YEAR = yr, GEAR = gr, LENGTH = target_bins,
        BOOT_MEAN = iss$p_bar, BOOT_SD = iss$p_sd, CI_LO = iss$ci_lo, CI_HI = iss$ci_hi
      )
    } else {
      cell_yg_rows[[gi]] <- data.table::data.table(
        YEAR = yr, GEAR = gr, SEX = rep(sexs, each = n_tbins), LENGTH = rep(target_bins, times = 3L),
        BOOT_MEAN = iss$p_bar, BOOT_SD = iss$p_sd, CI_LO = iss$ci_lo, CI_HI = iss$ci_hi
      )
    }
  }
  iss_yg_dt  <- data.table::rbindlist(iss_yg_rows)
  cell_yg_dt <- data.table::rbindlist(cell_yg_rows)

  LF1.1[iss_yg_dt, on = c("YEAR", "GEAR"), `:=`(
    BootESS = i.BootESS_NEW, BootESS_VR = i.BootESS_VR, BootESS_MC_CV = i.BootESS_MC_CV
  )]
  lf_key_yg <- if (!use_sex) c("YEAR", "GEAR", "LENGTH") else c("YEAR", "GEAR", "SEX", "LENGTH")
  LF1.1[cell_yg_dt, on = lf_key_yg, `:=`(
    BOOT_MEAN = i.BOOT_MEAN, BOOT_SD = i.BOOT_SD, CI_LO = i.CI_LO, CI_HI = i.CI_HI
  )]

  if (has_age_boot) {
    if (length(af_years) > 0L) {
      boot_ay    <- stats::setNames(res_boot[[3L]], as.character(af_years))
      ay_names   <- names(boot_ay)
      iss_ay_rows  <- vector("list", length(ay_names))
      cell_ay_rows <- vector("list", length(ay_names))
      for (ai in seq_along(ay_names)) {
        yr_c  <- ay_names[ai]
        yr    <- as.integer(yr_c)
        p_hat <- AF1[YEAR == yr]$FREQ
        iss   <- calc_iss_from_replicates(p_hat, boot_ay[[yr_c]])
        iss_ay_rows[[ai]] <- data.table::data.table(
          YEAR = yr, BootESS_AGE = iss$iss_hm, BootESS_AGE_VR = iss$iss_vr, BootESS_MC_CV = iss$mc_cv
        )
        if (!use_sex) {
          cell_ay_rows[[ai]] <- data.table::data.table(
            YEAR = yr, AGE = age_vec,
            BOOT_MEAN = iss$p_bar, BOOT_SD = iss$p_sd, CI_LO = iss$ci_lo, CI_HI = iss$ci_hi
          )
        } else {
          cell_ay_rows[[ai]] <- data.table::data.table(
            YEAR = yr, SEX = rep(sexs, each = K_ages), AGE = rep(age_vec, times = 3L),
            BOOT_MEAN = iss$p_bar, BOOT_SD = iss$p_sd, CI_LO = iss$ci_lo, CI_HI = iss$ci_hi
          )
        }
      }
      iss_ay_dt  <- data.table::rbindlist(iss_ay_rows)
      cell_ay_dt <- data.table::rbindlist(cell_ay_rows)
      AF1[iss_ay_dt, on = "YEAR", `:=`(
        BootESS = i.BootESS_AGE, BootESS_VR = i.BootESS_AGE_VR, BootESS_MC_CV = i.BootESS_MC_CV
      )]
      af_key_y <- if (!use_sex) c("YEAR", "AGE") else c("YEAR", "SEX", "AGE")
      AF1[cell_ay_dt, on = af_key_y, `:=`(
        BOOT_MEAN = i.BOOT_MEAN, BOOT_SD = i.BOOT_SD, CI_LO = i.CI_LO, CI_HI = i.CI_HI
      )]
    }

    if (nrow(af_yg_meta) > 0L) {
      boot_ayg      <- stats::setNames(res_boot[[4L]], af_yg_keys)
      n_ayg         <- nrow(af_yg_meta)
      iss_ayg_rows  <- vector("list", n_ayg)
      cell_ayg_rows <- vector("list", n_ayg)
      for (r_i in seq_len(n_ayg)) {
        yr    <- af_yg_meta$YEAR[r_i]
        gr    <- af_yg_meta$GEAR[r_i]
        key_c <- af_yg_keys[r_i]
        p_hat <- AF1.1[YEAR == yr & GEAR == gr]$FREQ
        iss   <- calc_iss_from_replicates(p_hat, boot_ayg[[key_c]])
        iss_ayg_rows[[r_i]] <- data.table::data.table(
          YEAR = yr, GEAR = gr, BootESS_AGE = iss$iss_hm, BootESS_AGE_VR = iss$iss_vr, BootESS_MC_CV = iss$mc_cv
        )
        if (!use_sex) {
          cell_ayg_rows[[r_i]] <- data.table::data.table(
            YEAR = yr, GEAR = gr, AGE = age_vec,
            BOOT_MEAN = iss$p_bar, BOOT_SD = iss$p_sd, CI_LO = iss$ci_lo, CI_HI = iss$ci_hi
          )
        } else {
          cell_ayg_rows[[r_i]] <- data.table::data.table(
            YEAR = yr, GEAR = gr, SEX = rep(sexs, each = K_ages), AGE = rep(age_vec, times = 3L),
            BOOT_MEAN = iss$p_bar, BOOT_SD = iss$p_sd, CI_LO = iss$ci_lo, CI_HI = iss$ci_hi
          )
        }
      }
      iss_ayg_dt  <- data.table::rbindlist(iss_ayg_rows)
      cell_ayg_dt <- data.table::rbindlist(cell_ayg_rows)
      AF1.1[iss_ayg_dt, on = c("YEAR", "GEAR"), `:=`(
        BootESS = i.BootESS_AGE, BootESS_VR = i.BootESS_AGE_VR, BootESS_MC_CV = i.BootESS_MC_CV
      )]
      af_key_yg <- if (!use_sex) c("YEAR", "GEAR", "AGE") else c("YEAR", "GEAR", "SEX", "AGE")
      AF1.1[cell_ayg_dt, on = af_key_yg, `:=`(
        BOOT_MEAN = i.BOOT_MEAN, BOOT_SD = i.BOOT_SD, CI_LO = i.CI_LO, CI_HI = i.CI_HI
      )]
    }

    populate_cond_table <- function(dt_cond, meta_dt, boot_list, slice_keys, val_col, val_vec, is_caal) {
      if (is.null(dt_cond) || nrow(dt_cond) == 0L || is.null(meta_dt) || nrow(meta_dt) == 0L) {
        return(dt_cond)
      }
      # Since dt_cond is sorted in exact (slice_keys, val_col) order with `length(val_vec)` rows per slice:
      n_sl <- nrow(meta_dt)
      K_v  <- length(val_vec)
      f_all <- dt_cond$FREQ
      ess_v <- numeric(n_sl)
      vr_v  <- numeric(n_sl)
      cv_v  <- numeric(n_sl)
      pp_v  <- numeric(n_sl)
      b_mean <- numeric(n_sl * K_v)
      b_sd   <- numeric(n_sl * K_v)
      b_lo   <- numeric(n_sl * K_v)
      b_hi   <- numeric(n_sl * K_v)

      for (si in seq_len(n_sl)) {
        rng_i <- ((si - 1L) * K_v + 1L):(si * K_v)
        p_hat_s <- f_all[rng_i]
        n_cap <- if (is_caal) meta_dt$NSAMP_BIN[si] else {
          if (meta_dt$NSAMP_AGE_CLASS[si] > 0L) meta_dt$NSAMP_AGE_CLASS[si] else NA_real_
        }
        d_fb  <- if (is_caal) meta_dt$DEFF_CAAL_BORROW[si] else 1.5
        iss_c <- calc_cond_iss_from_replicates(
          p_hat_s, boot_list[[si]],
          n_samp_cap = n_cap, deff_fallback = d_fb, cap_at_nsamp = is_caal
        )
        ess_v[si] <- iss_c$iss_hm
        vr_v[si]  <- iss_c$iss_vr
        cv_v[si]  <- iss_c$mc_cv
        pp_v[si]  <- iss_c$pos_prop
        b_mean[rng_i] <- iss_c$p_bar
        b_sd[rng_i]   <- iss_c$p_sd
        b_lo[rng_i]   <- iss_c$ci_lo
        b_hi[rng_i]   <- iss_c$ci_hi
      }

      dt_cond[, `:=`(
        BootESS       = rep(ess_v, each = K_v),
        BootESS_VR    = rep(vr_v,  each = K_v),
        BootESS_MC_CV = rep(cv_v,  each = K_v),
        BOOT_POS_PROP = rep(pp_v,  each = K_v),
        BOOT_MEAN     = b_mean,
        BOOT_SD       = b_sd,
        CI_LO         = b_lo,
        CI_HI         = b_hi
      )]
      dt_cond
    }

    if (do_caal) {
      CAAL1 <- populate_cond_table(
        CAAL1, caal_s_meta, res_boot[[5L]],
        if (!use_sex) c("YEAR", "LENGTH") else c("YEAR", "SEX", "LENGTH"),
        "AGE", age_vec, TRUE
      )
      if (!is.null(CAAL1.1) && nrow(CAAL1.1) > 0L) {
        CAAL1.1 <- populate_cond_table(
          CAAL1.1, caal_g_meta, res_boot[[6L]],
          if (!use_sex) c("YEAR", "GEAR", "LENGTH") else c("YEAR", "GEAR", "SEX", "LENGTH"),
          "AGE", age_vec, TRUE
        )
      }
    }

    if (do_claa) {
      CLAA1 <- populate_cond_table(
        CLAA1, claa_s_meta, res_boot[[7L]],
        if (!use_sex) c("YEAR", "AGE") else c("YEAR", "SEX", "AGE"),
        "LENGTH", target_bins, FALSE
      )
      if (!is.null(CLAA1.1) && nrow(CLAA1.1) > 0L) {
        CLAA1.1 <- populate_cond_table(
          CLAA1.1, claa_g_meta, res_boot[[8L]],
          if (!use_sex) c("YEAR", "GEAR", "AGE") else c("YEAR", "GEAR", "SEX", "AGE"),
          "LENGTH", target_bins, FALSE
        )
      }
    }
  }

  list(
    LF1        = LF1,
    LF1.1      = LF1.1,
    AF1        = AF1,
    AF1.1      = AF1.1,
    CAAL1      = CAAL1,
    CAAL1.1    = CAAL1.1,
    CLAA1      = CLAA1,
    CLAA1.1    = CLAA1.1,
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
#' @param alk_borrow Character strategy for length-sampled years with fewer than
#'   `min_ages` aged otoliths (including `0` otoliths):
#'   * `"none"` (default, Option 1): Strictly within-year empirical ALK; years
#'     with `< min_ages` otoliths are omitted from `age_single` / `age_by_gear`.
#'   * `"ialk"` (Option 2): Kimura & Chikuni (1987) / Hoenig & Heisey (1987)
#'     Iterated ALK (EM deconvolution) using the multi-year smoothed size-at-age
#'     inverse key \eqn{\hat{P}(L \mid A)} updated against each target year's
#'     1-cm catch-weighted length modes (avoids cross-year cohort smearing).
#'   * `"pool"` (Option 4): Multi-year pooled empirical forward ALK
#'     \eqn{\hat{P}_{\text{pool}}(A \mid L)} across all aged years (suitable for
#'     data-poor / low-recruitment-variability stocks).
#' @param min_ages Numeric minimum within-year aged otoliths required to use an
#'   annual empirical ALK (default `1L`). Years with `< min_ages` otoliths are
#'   omitted when `alk_borrow = "none"`, or estimated via `"ialk"` / `"pool"`
#'   when `alk_borrow` is enabled (set `min_ages = Inf` to apply `"ialk"` or
#'   `"pool"` across all years).
#' @param ialk_smooth_sd Numeric Gaussian kernel bandwidth (cm) applied across
#'   1-cm length bins when constructing the inverse key \eqn{\hat{P}(L \mid A)}
#'   for `alk_borrow = "ialk"` (default `1.5`).
#' @param ialk_max_iter Integer maximum EM iterations for `alk_borrow = "ialk"`
#'   (default `200L`).
#' @param ialk_tol Numeric EM convergence tolerance on `max(abs(pi_new - pi))`
#'   for `alk_borrow = "ialk"` (default `1e-7`).
#' @param conditional Character option requesting conditional composition tables
#'   and 3-stage bootstrap `BootESS` (default `"none"`):
#'   * `"none"`: Only marginal length (and marginal age when `AGE = TRUE`) tables.
#'   * `"caal"`: Empirical **Conditional Age-at-Length** \eqn{\hat{P}(A \mid L_{\text{bin}})}
#'     (`caal_single`, `caal_by_gear`) formatted for Stock Synthesis (`Lbin_lo = Lbin_hi = LENGTH`),
#'     with 3-stage (`Vessel -> Haul -> Otolith`) + Option A single-vessel `BootESS`
#'     capped at `NSAMP_BIN`.
#'   * `"claa"`: Catch-weighted **Conditional Length-at-Age** \eqn{\hat{P}(L_{\text{bin}} \mid A)}
#'     (`claa_single`, `claa_by_gear`) derived via Bayes' inversion of the joint
#'     1-cm catch-at-(length, age) surface (eliminating length-stratified otolith
#'     quota bias), with continuous `MEAN_LEN_AT_AGE`, `SD_LEN_AT_AGE`, and coupled
#'     two-stage `BootESS`.
#'   * `"both"`: Returns both `caal_*` and `claa_*` tables.
#' @param min_cond_samp Integer minimum aged specimens required to emit a CAAL
#'   length-bin slice or CLAA age-class slice (default `1L`).
#' @param boot_ess Logical; if `TRUE`, runs the 3-stage hierarchical bootstrap
#'   (`Vessel -> Haul -> Fish/Otolith`) with Option A Dirichlet-Multinomial
#'   variance borrowing on single-vessel/single-haul strata.
#' @param boot_n Integer number of bootstrap replicates (default `500L`).
#' @param boot_seed Optional integer random seed for exact bootstrap reproducibility.
#' @param default_deff Numeric fallback overdispersion design effect used only
#'   if zero multi-vessel strata exist across the dataset (default `3.0`).
#'
#' @return When `AGE = FALSE` and `conditional = "none"`, a 2-element
#'   `list(LF_single, LF_by_gear)` with `catch_coverage` and `borrowed_deff`
#'   attached as attributes. When `AGE = TRUE` (or `conditional != "none"`), a
#'   named list containing `length_single`, `length_by_gear`, `age_single`,
#'   `age_by_gear`, `catch_coverage`, `borrowed_deff`, plus `caal_single` /
#'   `caal_by_gear` (when `conditional` is `"caal"` or `"both"`) and
#'   `claa_single` / `claa_by_gear` (when `conditional` is `"claa"` or `"both"`).
#' @export
#' @references
#' Hoenig, J. M., & Heisey, D. M. (1987). Use of a log-linear model with the EM
#' algorithm to correct estimates of stock composition and to convert length to
#' age. *Transactions of the American Fisheries Society*, 116(2), 232-243.
#'
#' Hulson, P.-J. F., Hanselman, D. H., & Quinn, T. J. II (2012). Determining
#' effective sample size in integrated age-structured assessment models.
#' *ICES Journal of Marine Science*, 69(2), 281-292.
#'
#' Kimura, D. K., & Chikuni, S. (1987). Mixtures of empirical distributions: an
#' iterative application of the age-length key. *Biometrics*, 43(1), 23-35.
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
  alk_borrow = c("none", "ialk", "pool"),
  min_ages = 1L,
  ialk_smooth_sd = 1.5,
  ialk_max_iter = 200L,
  ialk_tol = 1e-7,
  conditional = c("none", "caal", "claa", "both"),
  min_cond_samp = 1L,
  boot_ess = FALSE,
  boot_n = 500L,
  boot_seed = NULL,
  default_deff = 3.0
) {
  alk_borrow  <- normalize_alk_borrow(alk_borrow)
  conditional <- normalize_conditional(conditional)
  if (conditional != "none" && !isTRUE(AGE)) AGE <- TRUE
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

  avewt_tier_summary <- CATCHT[, .(
    AVEWT_EXACT_PROP = sum(TONS[AVEWT_TIER == 1L]) / sum(TONS),
    AVEWT_GEAR_PROP  = sum(TONS[AVEWT_TIER %in% c(1L, 2L, 3L, 6L)]) / sum(TONS)
  ), by = .(YEAR)]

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
      BootESS       = NA_real_,
      BootESS_VR    = NA_real_,
      BootESS_MC_CV = NA_real_,
      df            = NA_real_,
      NSAMP         = sum(SUM_FREQUENCY),
      NHAUL         = data.table::uniqueN(HAUL_UID),
      NVESSEL       = data.table::uniqueN(VESSEL_UID),
      NSTRATA       = data.table::uniqueN(STRATA)
    ), by = .(YEAR)]
    LF1 <- merge(y7, ess1, by = "YEAR", all.x = TRUE)
    LF1[, `:=`(BOOT_MEAN = NA_real_, BOOT_SD = NA_real_, CI_LO = NA_real_, CI_HI = NA_real_)]
    data.table::setorder(LF1, YEAR, LENGTH)

    yg_pairs <- unique(y_kept[, .(YEAR, GEAR)])
    y4_g <- y_kept[, .(WEIGHT_GEAR = sum(WEIGHTX_GEAR)), by = .(YEAR, GEAR, LENGTH = LEN_BIN)]
    y4_g[, FREQ := WEIGHT_GEAR / sum(WEIGHT_GEAR), by = .(YEAR, GEAR)]

    grid2 <- yg_pairs[, .(LENGTH = target_bins), by = .(YEAR, GEAR)]
    y7_g <- merge(grid2, y4_g[, .(YEAR, GEAR, LENGTH, FREQ)], by = c("YEAR", "GEAR", "LENGTH"), all.x = TRUE)
    y7_g[is.na(FREQ), FREQ := 0]

    ess2 <- y_kept[, .(
      BootESS       = NA_real_,
      BootESS_VR    = NA_real_,
      BootESS_MC_CV = NA_real_,
      df            = NA_real_,
      NSAMP         = sum(SUM_FREQUENCY),
      NHAUL         = data.table::uniqueN(HAUL_UID),
      NVESSEL       = data.table::uniqueN(VESSEL_UID),
      NSTRATA       = data.table::uniqueN(STRATA)
    ), by = .(YEAR, GEAR)]
    LF1.1 <- merge(y7_g, ess2, by = c("YEAR", "GEAR"), all.x = TRUE)
    LF1.1 <- LF1.1[NSAMP > 0]
    LF1.1[, `:=`(BOOT_MEAN = NA_real_, BOOT_SD = NA_real_, CI_LO = NA_real_, CI_HI = NA_real_)]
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
      BootESS       = NA_real_,
      BootESS_VR    = NA_real_,
      BootESS_MC_CV = NA_real_,
      df            = NA_real_,
      NSAMP         = data.table::fifelse(is.na(NSAMP), 0, as.numeric(NSAMP)),
      NHAUL         = data.table::fifelse(is.na(NHAUL), 0L, NHAUL),
      NVESSEL       = data.table::fifelse(is.na(NVESSEL), 0L, NVESSEL),
      NSTRATA       = data.table::fifelse(is.na(NSTRATA), 0L, NSTRATA)
    )]
    data.table::setcolorder(ess1, c("YEAR", "SEX", "BootESS", "BootESS_VR", "BootESS_MC_CV", "df", "NSAMP", "NHAUL", "NVESSEL", "NSTRATA"))
    LF1 <- merge(y7, ess1, by = c("YEAR", "SEX"), all.x = TRUE)
    LF1[, `:=`(BOOT_MEAN = NA_real_, BOOT_SD = NA_real_, CI_LO = NA_real_, CI_HI = NA_real_)]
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
      BootESS       = NA_real_,
      BootESS_VR    = NA_real_,
      BootESS_MC_CV = NA_real_,
      df            = NA_real_,
      NSAMP         = data.table::fifelse(is.na(NSAMP), 0, as.numeric(NSAMP)),
      NHAUL         = data.table::fifelse(is.na(NHAUL), 0L, NHAUL),
      NVESSEL       = data.table::fifelse(is.na(NVESSEL), 0L, NVESSEL),
      NSTRATA       = data.table::fifelse(is.na(NSTRATA), 0L, NSTRATA)
    )]
    data.table::setcolorder(ess2, c("YEAR", "SEX", "GEAR", "BootESS", "BootESS_VR", "BootESS_MC_CV", "df", "NSAMP", "NHAUL", "NVESSEL", "NSTRATA"))
    LF1.1 <- merge(y7_g, ess2, by = c("YEAR", "SEX", "GEAR"), all.x = TRUE)
    LF1.1 <- LF1.1[NSAMP > 0]
    LF1.1[, `:=`(BOOT_MEAN = NA_real_, BOOT_SD = NA_real_, CI_LO = NA_real_, CI_HI = NA_real_)]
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

  # Diagnostic 5: AVEWT imputation tier share + Catch-weighted vs. Raw length shift (TVD & mean cm)
  mean_len_dt <- y_kept[, .(
    MEAN_LEN_WT  = sum(WEIGHTX * LENGTH) / sum(WEIGHTX),
    MEAN_LEN_RAW = sum(SUM_FREQUENCY * LENGTH) / sum(SUM_FREQUENCY)
  ), by = .(YEAR)]
  mean_len_dt[, MEAN_LEN_SHIFT := MEAN_LEN_WT - MEAN_LEN_RAW]

  if (!SEX) {
    raw_bin_dt <- y_kept[, .(RAW_N = sum(SUM_FREQUENCY)), by = .(YEAR, LENGTH = LEN_BIN)]
    raw_bin_dt[, P_RAW := RAW_N / sum(RAW_N), by = .(YEAR)]
    LF1[, FREQ_RAW := 0.0]
    LF1[raw_bin_dt, on = c("YEAR", "LENGTH"), FREQ_RAW := i.P_RAW]

    raw_bin_g <- y_kept[, .(RAW_N = sum(SUM_FREQUENCY)), by = .(YEAR, GEAR, LENGTH = LEN_BIN)]
    raw_bin_g[, P_RAW := RAW_N / sum(RAW_N), by = .(YEAR, GEAR)]
    LF1.1[, FREQ_RAW := 0.0]
    LF1.1[raw_bin_g, on = c("YEAR", "GEAR", "LENGTH"), FREQ_RAW := i.P_RAW]
  } else {
    raw_bin_dt <- y_kept[, .(RAW_N = sum(SUM_FREQUENCY)), by = .(YEAR, SEX, LENGTH = LEN_BIN)]
    raw_bin_dt[, P_RAW := RAW_N / sum(RAW_N), by = .(YEAR)]
    LF1[, FREQ_RAW := 0.0]
    LF1[raw_bin_dt, on = c("YEAR", "SEX", "LENGTH"), FREQ_RAW := i.P_RAW]

    raw_bin_g <- y_kept[, .(RAW_N = sum(SUM_FREQUENCY)), by = .(YEAR, GEAR, SEX, LENGTH = LEN_BIN)]
    raw_bin_g[, P_RAW := RAW_N / sum(RAW_N), by = .(YEAR, GEAR)]
    LF1.1[, FREQ_RAW := 0.0]
    LF1.1[raw_bin_g, on = c("YEAR", "GEAR", "SEX", "LENGTH"), FREQ_RAW := i.P_RAW]
  }
  tvd_dt <- LF1[, .(TVD_WT = 0.5 * sum(abs(FREQ - FREQ_RAW))), by = .(YEAR)]

  catch_cov_summary <- merge(catch_cov_summary, avewt_tier_summary, by = "YEAR", all.x = TRUE)
  catch_cov_summary <- merge(catch_cov_summary, mean_len_dt, by = "YEAR", all.x = TRUE)
  catch_cov_summary <- merge(catch_cov_summary, tvd_dt, by = "YEAR", all.x = TRUE)
  data.table::setorder(catch_cov_summary, YEAR)

  ## 4. Optional Catch-Weighted Fishery Age, CAAL, and CLAA Compositions
  ages    <- NULL
  AF1     <- NULL
  AF1.1   <- NULL
  CAAL1   <- NULL
  CAAL1.1 <- NULL
  CLAA1   <- NULL
  CLAA1.1 <- NULL
  want_caal <- conditional %in% c("caal", "both")
  want_claa <- conditional %in% c("claa", "both")

  if (AGE) {
    if (is.null(age_dt) || nrow(age_dt) == 0L) {
      warning("AGE = TRUE requested, but no observer age records were found.", call. = FALSE)
      AF1   <- data.table::data.table()
      AF1.1 <- data.table::data.table()
      if (want_caal) { CAAL1 <- data.table::data.table(); CAAL1.1 <- data.table::data.table() }
      if (want_claa) { CLAA1 <- data.table::data.table(); CLAA1.1 <- data.table::data.table() }
    } else {
      ages <- prepare_age_records(age_dt, min_age = min_age, max_age = max_age, valid_gears = valid_gears)
      if (nrow(ages) == 0L) {
        warning("AGE = TRUE requested, but no observer age records met min_age/gear filters.", call. = FALSE)
        AF1   <- data.table::data.table()
        AF1.1 <- data.table::data.table()
        if (want_caal) { CAAL1 <- data.table::data.table(); CAAL1.1 <- data.table::data.table() }
        if (want_claa) { CLAA1 <- data.table::data.table(); CLAA1.1 <- data.table::data.table() }
      } else {
        max_raw_len_age <- as.integer(ceiling(max(c(y_kept$LENGTH, ages$LENGTH, 1))))
        age_res <- project_alk_age_compositions(
          LF1                 = lf1_raw1cm,
          LF1.1               = lf2_raw1cm,
          ages                = ages,
          SEX                 = SEX,
          min_age             = min_age,
          max_age             = max_age,
          alk_by_gear         = alk_by_gear,
          alk_bin_fallback_cm = alk_bin_fallback_cm,
          alk_borrow          = alk_borrow,
          min_ages            = min_ages,
          max_raw_len         = max_raw_len_age,
          ialk_smooth_sd      = ialk_smooth_sd,
          ialk_max_iter       = ialk_max_iter,
          ialk_tol            = ialk_tol,
          do_claa             = want_claa,
          target_bins         = target_bins,
          min_cond_samp       = min_cond_samp
        )
        AF1   <- age_res$age_single
        AF1.1 <- age_res$age_by_gear
        if (want_claa) {
          CLAA1   <- age_res$claa_single
          CLAA1.1 <- age_res$claa_by_gear
        }
        if (want_caal) {
          caal_res <- compute_caal_compositions(
            ages                = ages[YEAR %in% years_present],
            target_bins         = target_bins,
            SEX                 = SEX,
            min_age             = min_age,
            max_age             = max_age,
            min_cond_samp       = min_cond_samp,
            alk_bin_fallback_cm = alk_bin_fallback_cm
          )
          CAAL1   <- caal_res$caal_single
          CAAL1.1 <- caal_res$caal_by_gear
        }
        if (nrow(AF1) > 0L) {
          AF1[, `:=`(
            BootESS = NA_real_, BootESS_VR = NA_real_, BootESS_MC_CV = NA_real_,
            BOOT_MEAN = NA_real_, BOOT_SD = NA_real_, CI_LO = NA_real_, CI_HI = NA_real_
          )]
        }
        if (nrow(AF1.1) > 0L) {
          AF1.1[, `:=`(
            BootESS = NA_real_, BootESS_VR = NA_real_, BootESS_MC_CV = NA_real_,
            BOOT_MEAN = NA_real_, BOOT_SD = NA_real_, CI_LO = NA_real_, CI_HI = NA_real_
          )]
        }
      }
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
      alk_borrow          = alk_borrow,
      min_ages            = min_ages,
      ialk_smooth_sd      = ialk_smooth_sd,
      ialk_max_iter       = ialk_max_iter,
      ialk_tol            = ialk_tol,
      conditional         = conditional,
      CAAL1               = CAAL1,
      CAAL1.1             = CAAL1.1,
      CLAA1               = CLAA1,
      CLAA1.1             = CLAA1.1,
      boot_n              = boot_n,
      boot_seed           = boot_seed,
      default_deff        = default_deff
    )
    LF1        <- boot_out$LF1
    LF1.1      <- boot_out$LF1.1
    AF1        <- boot_out$AF1
    AF1.1      <- boot_out$AF1.1
    CAAL1      <- boot_out$CAAL1
    CAAL1.1    <- boot_out$CAAL1.1
    CLAA1      <- boot_out$CLAA1
    CLAA1.1    <- boot_out$CLAA1.1
    deff_table <- boot_out$deff_table
  }

  if (!AGE) {
    out <- list(LF1, LF1.1)
    attr(out, "catch_coverage") <- catch_cov_summary
    attr(out, "borrowed_deff")  <- deff_table
    return(out)
  }

  out_named <- list(
    length_single  = LF1,
    length_by_gear = LF1.1,
    age_single     = AF1,
    age_by_gear    = AF1.1,
    catch_coverage = catch_cov_summary,
    borrowed_deff  = deff_table
  )
  if (want_caal) {
    out_named$caal_single  <- CAAL1
    out_named$caal_by_gear <- CAAL1.1
  }
  if (want_claa) {
    out_named$claa_single  <- CLAA1
    out_named$claa_by_gear <- CLAA1.1
  }
  out_named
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
  alk_bin_fallback_cm = 5L,
  alk_borrow = "none",
  min_ages = 1L,
  max_raw_len = NULL,
  ialk_smooth_sd = 1.5,
  ialk_max_iter = 200L,
  ialk_tol = 1e-7,
  do_claa = FALSE,
  target_bins = NULL,
  min_cond_samp = 1L
) {
  alk_borrow <- normalize_alk_borrow(alk_borrow)
  min_ages_num <- as.numeric(min_ages)
  if (is.na(min_ages_num) || min_ages_num < 1) min_ages_num <- 1
  min_cond_n <- max(1L, as.integer(round(min_cond_samp)))

  age_vec <- seq.int(as.integer(min_age), as.integer(max_age))
  K_ages <- length(age_vec)
  sexs <- c("1", "2", "3")
  bw <- max(1L, as.integer(alk_bin_fallback_cm))
  if (is.null(max_raw_len)) {
    max_raw_len <- as.integer(ceiling(max(c(LF1$LENGTH, ages$LENGTH, 1))))
  }

  do_claa <- isTRUE(do_claa) && !is.null(target_bins) && length(target_bins) > 0L
  if (do_claa) {
    K_bins <- length(target_bins)
    raw_len_seq <- as.numeric(seq_len(max_raw_len))
    raw_to_bin  <- match(map_to_len_bins(raw_len_seq, target_bins), target_bins)
  }

  ages <- data.table::copy(ages)
  ages[, L_COARSE := floor(LENGTH / bw) * bw]

  all_lf_years <- sort(unique(LF1$YEAR))
  yr_age_totals <- ages[, .(N_TOT = .N), by = .(YEAR)]
  annual_years <- sort(intersect(all_lf_years, yr_age_totals[N_TOT >= min_ages_num, YEAR]))
  borrow_years <- if (alk_borrow == "none") integer(0) else sort(setdiff(all_lf_years, annual_years))

  if (length(annual_years) == 0L && length(borrow_years) == 0L) {
    return(list(
      age_single  = data.table::data.table(),
      age_by_gear = data.table::data.table(),
      claa_single = if (do_claa) data.table::data.table() else NULL,
      claa_by_gear = if (do_claa) data.table::data.table() else NULL
    ))
  }

  # Helper converting 1-cm joint surface (proj_dt or dense vector + ALK/IALK) into binned CLAA rows
  build_claa_from_proj_dt <- function(proj_dt, grp_cols, method_str) {
    if (is.null(proj_dt) || nrow(proj_dt) == 0L) return(data.table::data.table())
    pdt <- data.table::copy(proj_dt)
    pdt[, `:=`(
      LEN_INT  = pmax(1L, pmin(max_raw_len, as.integer(round(LENGTH)))),
      JOINT_WT = FREQ * P_AGE
    )]
    yr_grp <- intersect(c("YEAR", "GEAR"), grp_cols)
    pdt[, JOINT_WT := JOINT_WT / sum(JOINT_WT), by = yr_grp]

    age_grp <- c(grp_cols, "AGE")
    pdt[, AGE := AGE_BIN]
    meta_a <- pdt[, .(
      CATCH_AGE_PROP  = sum(JOINT_WT),
      MEAN_LEN_AT_AGE = sum(LEN_INT * JOINT_WT) / sum(JOINT_WT)
    ), by = age_grp]
    meta_a <- meta_a[CATCH_AGE_PROP > 1e-8]
    if (nrow(meta_a) == 0L) return(data.table::data.table())

    pdt <- merge(pdt, meta_a, by = age_grp)
    sd_dt <- pdt[, .(
      SD_LEN_AT_AGE = sqrt(pmax(0.0, sum(((LEN_INT - MEAN_LEN_AT_AGE[1L])^2) * JOINT_WT) / sum(JOINT_WT)))
    ), by = age_grp]
    meta_a <- merge(meta_a, sd_dt, by = age_grp)
    meta_a[, ALK_METHOD := method_str]
    data.table::setorderv(meta_a, age_grp)
    meta_a[, SLICE_ID := .I]

    pdt[, LEN_BIN := target_bins[raw_to_bin[LEN_INT]]]
    bin_wt <- pdt[, .(WT_B = sum(JOINT_WT)), by = c(age_grp, "LEN_BIN")]
    bin_wt[, FREQ := WT_B / sum(WT_B), by = age_grp]
    bin_wt <- merge(bin_wt, meta_a[, c(age_grp, "SLICE_ID"), with = FALSE], by = age_grp)

    grid_c <- meta_a[, .(LENGTH = target_bins),
                     by = c(age_grp, "SLICE_ID", "CATCH_AGE_PROP", "MEAN_LEN_AT_AGE", "SD_LEN_AT_AGE", "ALK_METHOD")]
    out_c <- merge(grid_c, bin_wt[, .(SLICE_ID, LENGTH = LEN_BIN, FREQ)], by = c("SLICE_ID", "LENGTH"), all.x = TRUE)
    out_c[is.na(FREQ), FREQ := 0.0]
    out_c[, SLICE_ID := NULL]
    out_c
  }

  build_claa_from_bor_vec <- function(p_raw_vec, mode_ialk, prob_base = NULL, prob_s1 = NULL, prob_s2 = NULL,
                                      G_base = NULL, G_s_list = NULL, pi_age = NULL,
                                      yr_val, gr_val = NULL, method_str) {
    n_sx <- if (SEX) 3L else 1L
    j_list <- vector("list", n_sx)
    tot_all <- 0.0
    for (sx in seq_len(n_sx)) {
      p_sl <- if (SEX) p_raw_vec[((sx - 1L) * max_raw_len + 1L):(sx * max_raw_len)] else p_raw_vec
      jr <- matrix(0.0, nrow = max_raw_len, ncol = K_ages)
      pos_l <- which(p_sl > 0)
      if (!mode_ialk) {
        pr_m <- if (!SEX || sx == 3L) prob_base else if (sx == 1L) prob_s1 else prob_s2
        if (length(pos_l) > 0L) jr[pos_l, ] <- p_sl[pos_l] * pr_m[pos_l, , drop = FALSE]
      } else {
        G_m <- if (!SEX || sx == 3L) G_base else G_s_list[[sx]]
        pi_sl <- if (SEX) pi_age[((sx - 1L) * K_ages + 1L):(sx * K_ages)] else pi_age
        if (sum(pi_sl) > 0 && length(pos_l) > 0L) {
          for (l in pos_l) {
            g_pi <- G_m[l, ] * pi_sl
            den  <- sum(g_pi)
            if (den > 1e-30) jr[l, ] <- (p_sl[l] / den) * g_pi
          }
        }
      }
      j_list[[sx]] <- jr
      tot_all <- tot_all + sum(jr)
    }
    if (tot_all <= 0) return(data.table::data.table())

    rows_out <- list()
    for (sx in seq_len(n_sx)) {
      jr <- j_list[[sx]] / tot_all
      for (a_i in seq_len(K_ages)) {
        col_j <- jr[, a_i]
        t_ja  <- sum(col_j)
        if (t_ja < 1e-4) next
        mu_la <- sum(raw_len_seq * col_j) / t_ja
        sd_la <- sqrt(max(0.0, sum(((raw_len_seq - mu_la)^2) * col_j) / t_ja))
        jb    <- numeric(K_bins)
        rs_b  <- rowsum(matrix(col_j, ncol = 1L), raw_to_bin, reorder = TRUE)
        jb[as.integer(rownames(rs_b))] <- rs_b[, 1L]
        jb <- jb / sum(jb)

        dt_one <- data.table::data.table(YEAR = yr_val)
        if (!is.null(gr_val)) dt_one[, GEAR := gr_val]
        if (SEX) dt_one[, SEX := sexs[sx]]
        dt_one <- dt_one[, .(
          AGE             = age_vec[a_i],
          LENGTH          = target_bins,
          FREQ            = jb,
          CATCH_AGE_PROP  = t_ja,
          MEAN_LEN_AT_AGE = mu_la,
          SD_LEN_AT_AGE   = sd_la,
          ALK_METHOD      = method_str
        ), by = names(dt_one)]
        rows_out[[length(rows_out) + 1L]] <- dt_one
      }
    }
    if (length(rows_out) == 0L) data.table::data.table() else data.table::rbindlist(rows_out)
  }

  make_alk <- function(dt, by_cols) {
    cnt <- dt[, .(N_AGE = .N), by = c(by_cols, "AGE_BIN")]
    cnt[, P_AGE := N_AGE / sum(N_AGE), by = by_cols]
    cnt[, N_AGE := NULL]
    cnt
  }

  # Helper converting raw 1-cm LF slice for one year (or year-gear) into dense vector
  lf_slice_to_raw_vec <- function(sub_dt, use_sex_flag) {
    li <- pmax(1L, pmin(max_raw_len, as.integer(round(sub_dt$LENGTH))))
    if (!use_sex_flag) {
      vec <- numeric(max_raw_len)
      for (k in seq_along(li)) vec[li[k]] <- vec[li[k]] + sub_dt$FREQ[k]
    } else {
      vec <- numeric(3L * max_raw_len)
      si <- match(sub_dt$SEX, sexs)
      ok <- !is.na(si)
      ci <- (si[ok] - 1L) * max_raw_len + li[ok]
      fq <- sub_dt$FREQ[ok]
      for (k in seq_along(ci)) vec[ci[k]] <- vec[ci[k]] + fq[k]
    }
    sv <- sum(vec)
    if (sv > 0) vec / sv else vec
  }

  ## ---------------------------------------------------------------------------
  ## Part 1: Annual Empirical ALK for `annual_years` (`N_TOT >= min_ages`)
  ## ---------------------------------------------------------------------------
  AF1_ann    <- NULL
  AF11_ann   <- NULL
  CLAA1_ann  <- NULL
  CLAA11_ann <- NULL
  if (length(annual_years) > 0L) {
    ages_ann <- ages[YEAR %in% annual_years]
    alk_y_len    <- make_alk(ages_ann, c("YEAR", "LENGTH"))
    alk_y_coarse <- make_alk(ages_ann, c("YEAR", "L_COARSE"))
    alk_ys_len   <- make_alk(ages_ann[SEX %in% c("1", "2")], c("YEAR", "SEX", "LENGTH"))
    alk_yg_len   <- make_alk(ages_ann, c("YEAR", "GEAR", "LENGTH"))
    alk_ygs_len  <- make_alk(ages_ann[SEX %in% c("1", "2")], c("YEAR", "GEAR", "SEX", "LENGTH"))

    # A1. Single-Fleet Annual
    lf_s <- data.table::copy(LF1[YEAR %in% annual_years & FREQ > 0])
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

      grid_s <- data.table::CJ(YEAR = sort(unique(af_raw$YEAR)), AGE = age_vec)
      AF1_ann <- merge(grid_s, af_raw[, .(YEAR, AGE, FREQ)], by = c("YEAR", "AGE"), all.x = TRUE)
      AF1_ann[is.na(FREQ), FREQ := 0]
      AF1_ann <- merge(AF1_ann, cov_s, by = "YEAR", all.x = TRUE)
      AF1_ann[, ALK_METHOD := "annual"]
    } else {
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

      grid_s <- data.table::CJ(YEAR = sort(unique(af_raw$YEAR)), SEX = sexs, AGE = age_vec)
      AF1_ann <- merge(grid_s, af_raw[, .(YEAR, SEX, AGE, FREQ)], by = c("YEAR", "SEX", "AGE"), all.x = TRUE)
      AF1_ann[is.na(FREQ), FREQ := 0]
      AF1_ann[, ALK_METHOD := "annual"]
    }

    # B1. Multi-Gear Annual
    lf_g <- data.table::copy(LF1.1[YEAR %in% annual_years & FREQ > 0])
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

      yg_aged <- unique(af_g_raw[, .(YEAR, GEAR)])
      grid_g <- yg_aged[, .(AGE = age_vec), by = .(YEAR, GEAR)]
      AF11_ann <- merge(grid_g, af_g_raw[, .(YEAR, GEAR, AGE, FREQ)], by = c("YEAR", "GEAR", "AGE"), all.x = TRUE)
      AF11_ann[is.na(FREQ), FREQ := 0]
      AF11_ann[, ALK_METHOD := "annual"]
    } else {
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

      yg_aged <- unique(af_g_raw[, .(YEAR, GEAR)])
      grid_g <- yg_aged[, data.table::CJ(SEX = sexs, AGE = age_vec), by = .(YEAR, GEAR)]
      AF11_ann <- merge(grid_g, af_g_raw[, .(YEAR, GEAR, SEX, AGE, FREQ)],
                        by = c("YEAR", "GEAR", "SEX", "AGE"), all.x = TRUE)
      AF11_ann[is.na(FREQ), FREQ := 0]
      AF11_ann[, ALK_METHOD := "annual"]
    }

    if (do_claa) {
      CLAA1_ann  <- build_claa_from_proj_dt(proj_s, if (!SEX) "YEAR" else c("YEAR", "SEX"), "annual")
      CLAA11_ann <- build_claa_from_proj_dt(proj_g, if (!SEX) c("YEAR", "GEAR") else c("YEAR", "GEAR", "SEX"), "annual")
    }
  }

  ## ---------------------------------------------------------------------------
  ## Part 2: Borrowed Years (`"pool"` or `"ialk"` for `N_TOT < min_ages`)
  ## ---------------------------------------------------------------------------
  AF1_bor    <- NULL
  AF11_bor   <- NULL
  CLAA1_bor  <- NULL
  CLAA11_bor <- NULL
  if (length(borrow_years) > 0L) {
    l_to_coarse <- as.integer(floor(seq_len(max_raw_len) / bw)) + 1L
    n_coarse <- max(l_to_coarse)

    # Assemble multi-year pooled count matrices across ALL available otoliths in `ages`
    ages_m <- data.table::copy(ages)
    ages_m[, `:=`(
      LEN_INT = pmax(1L, pmin(max_raw_len, as.integer(round(LENGTH)))),
      SEX_INT = match(SEX, sexs),
      AGE_INT = match(AGE_BIN, age_vec)
    )]
    ages_m <- ages_m[!is.na(AGE_INT) & !is.na(SEX_INT)]

    pool_cnt_all <- matrix(0.0, nrow = max_raw_len, ncol = K_ages)
    pool_cnt_s   <- if (SEX) list(matrix(0.0, max_raw_len, K_ages), matrix(0.0, max_raw_len, K_ages)) else NULL
    pool_cnt_g   <- list()
    pool_cnt_gs  <- list()

    agg_all <- ages_m[, .(CNT = .N), by = .(GEAR, SEX_INT, LEN_INT, AGE_INT)]
    for (r_i in seq_len(nrow(agg_all))) {
      gr <- agg_all$GEAR[r_i]
      sx <- agg_all$SEX_INT[r_i]
      ll <- agg_all$LEN_INT[r_i]
      aa <- agg_all$AGE_INT[r_i]
      cc <- agg_all$CNT[r_i]

      pool_cnt_all[ll, aa] <- pool_cnt_all[ll, aa] + cc
      if (SEX && sx <= 2L) pool_cnt_s[[sx]][ll, aa] <- pool_cnt_s[[sx]][ll, aa] + cc

      if (is.null(pool_cnt_g[[gr]])) pool_cnt_g[[gr]] <- matrix(0.0, max_raw_len, K_ages)
      pool_cnt_g[[gr]][ll, aa] <- pool_cnt_g[[gr]][ll, aa] + cc
      if (SEX) {
        if (is.null(pool_cnt_gs[[gr]])) {
          pool_cnt_gs[[gr]] <- list(matrix(0.0, max_raw_len, K_ages), matrix(0.0, max_raw_len, K_ages))
        }
        if (sx <= 2L) pool_cnt_gs[[gr]][[sx]][ll, aa] <- pool_cnt_gs[[gr]][[sx]][ll, aa] + cc
      }
    }

    if (alk_borrow == "pool") {
      pool_cnt_yc <- matrix(0.0, nrow = n_coarse, ncol = K_ages)
      for (ll in seq_len(max_raw_len)) {
        rs_l <- sum(pool_cnt_all[ll, ])
        if (rs_l > 0) {
          cc_idx <- l_to_coarse[ll]
          pool_cnt_yc[cc_idx, ] <- pool_cnt_yc[cc_idx, ] + pool_cnt_all[ll, ]
        }
      }
      p_pool_yc  <- norm_alk_coarse_nearest(pool_cnt_yc)[l_to_coarse, , drop = FALSE]
      p_pool_all <- norm_alk_with_fallback(pool_cnt_all, p_pool_yc)
      exact_1cm_pos <- which(rowSums(pool_cnt_all) > 0)
      if (SEX) {
        p_pool_s1 <- norm_alk_with_fallback(pool_cnt_s[[1L]], p_pool_all)
        p_pool_s2 <- norm_alk_with_fallback(pool_cnt_s[[2L]], p_pool_all)
      }
    } else if (alk_borrow == "ialk") {
      S_kern_pt <- make_ialk_smoother(max_raw_len, ialk_smooth_sd)
      G_all_pt  <- counts_to_ialk_G(pool_cnt_all, S_kern_pt, fallback_G = NULL, min_col_n = 1L)
      G_s_pt <- if (SEX) {
        list(
          counts_to_ialk_G(pool_cnt_s[[1L]], S_kern_pt, G_all_pt, 5L),
          counts_to_ialk_G(pool_cnt_s[[2L]], S_kern_pt, G_all_pt, 5L)
        )
      } else NULL
    }

    # A2. Single-Fleet Borrowed Years
    claa_bor_s_list <- list()
    bor_s_rows <- lapply(borrow_years, function(yr_b) {
      sub_lf <- LF1[YEAR == yr_b & FREQ > 0]
      p_raw <- lf_slice_to_raw_vec(sub_lf, SEX)
      if (alk_borrow == "pool") {
        p_age <- project_forward_alk_vec(p_raw, max_raw_len, SEX, p_pool_all,
                                         if (SEX) p_pool_s1 else NULL, if (SEX) p_pool_s2 else NULL)
        cov_val <- if (!SEX) sum(p_raw[exact_1cm_pos]) else NA_real_
        if (do_claa) {
          claa_bor_s_list[[length(claa_bor_s_list) + 1L]] <<- build_claa_from_bor_vec(
            p_raw, FALSE, prob_base = p_pool_all,
            prob_s1 = if (SEX) p_pool_s1 else NULL, prob_s2 = if (SEX) p_pool_s2 else NULL,
            yr_val = yr_b, method_str = "pool"
          )
        }
      } else {
        p_age <- deconvolve_ialk_vec(p_raw, max_raw_len, SEX, G_all_pt, G_s_pt,
                                     max_iter = ialk_max_iter, tol = ialk_tol)
        cov_val <- NA_real_
        if (do_claa) {
          claa_bor_s_list[[length(claa_bor_s_list) + 1L]] <<- build_claa_from_bor_vec(
            p_raw, TRUE, G_base = G_all_pt, G_s_list = G_s_pt, pi_age = p_age,
            yr_val = yr_b, method_str = "ialk"
          )
        }
      }
      if (!SEX) {
        data.table::data.table(
          YEAR = yr_b, AGE = age_vec, FREQ = p_age,
          ALK_EXACT_COV = cov_val, ALK_METHOD = alk_borrow
        )
      } else {
        data.table::data.table(
          YEAR = yr_b, SEX = rep(sexs, each = K_ages), AGE = rep(age_vec, times = 3L),
          FREQ = p_age, ALK_METHOD = alk_borrow
        )
      }
    })
    AF1_bor <- data.table::rbindlist(bor_s_rows, use.names = TRUE, fill = TRUE)
    if (do_claa && length(claa_bor_s_list) > 0L) {
      CLAA1_bor <- data.table::rbindlist(claa_bor_s_list, use.names = TRUE, fill = TRUE)
    }

    # B2. Multi-Gear Borrowed Years
    claa_bor_g_list <- list()
    yg_bor <- unique(LF1.1[YEAR %in% borrow_years & FREQ > 0, .(YEAR, GEAR)])
    data.table::setorder(yg_bor, YEAR, GEAR)
    if (nrow(yg_bor) > 0L) {
      bor_g_rows <- lapply(seq_len(nrow(yg_bor)), function(r_i) {
        yr_b <- yg_bor$YEAR[r_i]
        gr_b <- yg_bor$GEAR[r_i]
        sub_lfg <- LF1.1[YEAR == yr_b & GEAR == gr_b & FREQ > 0]
        p_raw <- lf_slice_to_raw_vec(sub_lfg, SEX)

        if (alk_borrow == "pool") {
          pg_base <- if (alk_by_gear && !is.null(pool_cnt_g[[gr_b]])) {
            norm_alk_with_fallback(pool_cnt_g[[gr_b]], p_pool_all)
          } else {
            p_pool_all
          }
          if (!SEX) {
            p_age <- project_forward_alk_vec(p_raw, max_raw_len, FALSE, pg_base)
            pg1 <- NULL; pg2 <- NULL
          } else {
            if (alk_by_gear && !is.null(pool_cnt_gs[[gr_b]])) {
              fb1 <- norm_alk_with_fallback(pool_cnt_g[[gr_b]], p_pool_s1)
              fb2 <- norm_alk_with_fallback(pool_cnt_g[[gr_b]], p_pool_s2)
              pg1 <- norm_alk_with_fallback(pool_cnt_gs[[gr_b]][[1L]], fb1)
              pg2 <- norm_alk_with_fallback(pool_cnt_gs[[gr_b]][[2L]], fb2)
            } else {
              pg1 <- p_pool_s1
              pg2 <- p_pool_s2
            }
            p_age <- project_forward_alk_vec(p_raw, max_raw_len, TRUE, pg_base, pg1, pg2)
          }
          if (do_claa) {
            claa_bor_g_list[[length(claa_bor_g_list) + 1L]] <<- build_claa_from_bor_vec(
              p_raw, FALSE, prob_base = pg_base, prob_s1 = pg1, prob_s2 = pg2,
              yr_val = yr_b, gr_val = gr_b, method_str = "pool"
            )
          }
        } else {
          Gg_pt <- if (alk_by_gear && !is.null(pool_cnt_g[[gr_b]])) {
            counts_to_ialk_G(pool_cnt_g[[gr_b]], S_kern_pt, G_all_pt, 5L)
          } else {
            G_all_pt
          }
          Ggs_pt <- if (SEX) {
            if (alk_by_gear && !is.null(pool_cnt_gs[[gr_b]])) {
              list(
                counts_to_ialk_G(pool_cnt_gs[[gr_b]][[1L]], S_kern_pt, Gg_pt, 5L),
                counts_to_ialk_G(pool_cnt_gs[[gr_b]][[2L]], S_kern_pt, Gg_pt, 5L)
              )
            } else {
              G_s_pt
            }
          } else NULL
          p_age <- deconvolve_ialk_vec(p_raw, max_raw_len, SEX, Gg_pt, Ggs_pt,
                                       max_iter = ialk_max_iter, tol = ialk_tol)
          if (do_claa) {
            claa_bor_g_list[[length(claa_bor_g_list) + 1L]] <<- build_claa_from_bor_vec(
              p_raw, TRUE, G_base = Gg_pt, G_s_list = Ggs_pt, pi_age = p_age,
              yr_val = yr_b, gr_val = gr_b, method_str = "ialk"
            )
          }
        }

        if (!SEX) {
          data.table::data.table(YEAR = yr_b, GEAR = gr_b, AGE = age_vec, FREQ = p_age, ALK_METHOD = alk_borrow)
        } else {
          data.table::data.table(
            YEAR = yr_b, GEAR = gr_b, SEX = rep(sexs, each = K_ages),
            AGE = rep(age_vec, times = 3L), FREQ = p_age, ALK_METHOD = alk_borrow
          )
        }
      })
      AF11_bor <- data.table::rbindlist(bor_g_rows, use.names = TRUE, fill = TRUE)
      if (do_claa && length(claa_bor_g_list) > 0L) {
        CLAA11_bor <- data.table::rbindlist(claa_bor_g_list, use.names = TRUE, fill = TRUE)
      }
    }
  }

  ## ---------------------------------------------------------------------------
  ## Part 3: Combine Annual + Borrowed Tables & Attach Within-Year Sample Sizes
  ## ---------------------------------------------------------------------------
  AF1 <- data.table::rbindlist(list(AF1_ann, AF1_bor), use.names = TRUE, fill = TRUE)
  AF1.1 <- data.table::rbindlist(list(AF11_ann, AF11_bor), use.names = TRUE, fill = TRUE)

  if (!SEX) {
    samp_s <- ages[, .(
      NSAMP_AGE   = .N,
      NHAUL_AGE   = data.table::uniqueN(HAUL_UID),
      NVESSEL_AGE = data.table::uniqueN(VESSEL_UID)
    ), by = .(YEAR)]
    if (nrow(AF1) > 0L) {
      AF1 <- merge(AF1, samp_s, by = "YEAR", all.x = TRUE)
      AF1[is.na(NSAMP_AGE), `:=`(NSAMP_AGE = 0L, NHAUL_AGE = 0L, NVESSEL_AGE = 0L)]
      data.table::setcolorder(AF1, c("YEAR", "AGE", "FREQ", "NSAMP_AGE", "NHAUL_AGE", "NVESSEL_AGE", "ALK_EXACT_COV", "ALK_METHOD"))
      data.table::setorder(AF1, YEAR, AGE)
    }

    samp_g <- ages[, .(
      NSAMP_AGE   = .N,
      NHAUL_AGE   = data.table::uniqueN(HAUL_UID),
      NVESSEL_AGE = data.table::uniqueN(VESSEL_UID)
    ), by = .(YEAR, GEAR)]
    if (nrow(AF1.1) > 0L) {
      AF1.1 <- merge(AF1.1, samp_g, by = c("YEAR", "GEAR"), all.x = TRUE)
      AF1.1[is.na(NSAMP_AGE), `:=`(NSAMP_AGE = 0L, NHAUL_AGE = 0L, NVESSEL_AGE = 0L)]
      data.table::setcolorder(AF1.1, c("YEAR", "GEAR", "AGE", "FREQ", "NSAMP_AGE", "NHAUL_AGE", "NVESSEL_AGE", "ALK_METHOD"))
      data.table::setorder(AF1.1, YEAR, GEAR, AGE)
    }
  } else {
    samp_s <- ages[, .(
      NSAMP_AGE   = .N,
      NHAUL_AGE   = data.table::uniqueN(HAUL_UID),
      NVESSEL_AGE = data.table::uniqueN(VESSEL_UID)
    ), by = .(YEAR, SEX)]
    if (nrow(AF1) > 0L) {
      AF1 <- merge(AF1, samp_s, by = c("YEAR", "SEX"), all.x = TRUE)
      AF1[is.na(NSAMP_AGE), `:=`(NSAMP_AGE = 0L, NHAUL_AGE = 0L, NVESSEL_AGE = 0L)]
      data.table::setcolorder(AF1, c("YEAR", "SEX", "AGE", "FREQ", "NSAMP_AGE", "NHAUL_AGE", "NVESSEL_AGE", "ALK_METHOD"))
      data.table::setorder(AF1, YEAR, SEX, AGE)
    }

    samp_g <- ages[, .(
      NSAMP_AGE   = .N,
      NHAUL_AGE   = data.table::uniqueN(HAUL_UID),
      NVESSEL_AGE = data.table::uniqueN(VESSEL_UID)
    ), by = .(YEAR, GEAR, SEX)]
    if (nrow(AF1.1) > 0L) {
      AF1.1 <- merge(AF1.1, samp_g, by = c("YEAR", "GEAR", "SEX"), all.x = TRUE)
      AF1.1[is.na(NSAMP_AGE), `:=`(NSAMP_AGE = 0L, NHAUL_AGE = 0L, NVESSEL_AGE = 0L)]
      data.table::setcolorder(AF1.1, c("YEAR", "GEAR", "SEX", "AGE", "FREQ", "NSAMP_AGE", "NHAUL_AGE", "NVESSEL_AGE", "ALK_METHOD"))
      data.table::setorder(AF1.1, YEAR, GEAR, SEX, AGE)
    }
  }

  CLAA1  <- NULL
  CLAA11 <- NULL
  if (do_claa) {
    finalize_claa <- function(claa_dt, by_age_cols, pool_age_cols) {
      if (is.null(claa_dt) || nrow(claa_dt) == 0L) return(data.table::data.table())
      cnt_ann  <- ages[, .(NSAMP_AGE_CLASS = .N), by = c(setdiff(by_age_cols, "AGE"), "AGE_BIN")]
      data.table::setnames(cnt_ann, "AGE_BIN", "AGE")
      cnt_pool <- ages[, .(POOL_NSAMP = .N), by = c(setdiff(pool_age_cols, "AGE"), "AGE_BIN")]
      data.table::setnames(cnt_pool, "AGE_BIN", "AGE")

      out <- merge(claa_dt, cnt_ann, by = by_age_cols, all.x = TRUE)
      out[is.na(NSAMP_AGE_CLASS), NSAMP_AGE_CLASS := 0L]
      out <- merge(out, cnt_pool, by = pool_age_cols, all.x = TRUE)
      out[is.na(POOL_NSAMP), POOL_NSAMP := 0L]

      out <- out[
        (ALK_METHOD == "annual" & NSAMP_AGE_CLASS >= min_cond_n & CATCH_AGE_PROP > 1e-8) |
          (ALK_METHOD != "annual" & POOL_NSAMP >= min_cond_n & CATCH_AGE_PROP >= 1e-4)
      ]
      out[, POOL_NSAMP := NULL]
      if (nrow(out) == 0L) return(data.table::data.table())

      out[, `:=`(
        BootESS = NA_real_, BootESS_VR = NA_real_, BootESS_MC_CV = NA_real_,
        BOOT_POS_PROP = NA_real_, BOOT_MEAN = NA_real_, BOOT_SD = NA_real_,
        CI_LO = NA_real_, CI_HI = NA_real_
      )]
      ord_c <- c(by_age_cols, "LENGTH")
      data.table::setcolorder(
        out,
        c(ord_c, "FREQ", "CATCH_AGE_PROP", "MEAN_LEN_AT_AGE", "SD_LEN_AT_AGE",
          "NSAMP_AGE_CLASS", "ALK_METHOD", "BootESS", "BootESS_VR", "BootESS_MC_CV",
          "BOOT_POS_PROP", "BOOT_MEAN", "BOOT_SD", "CI_LO", "CI_HI")
      )
      data.table::setorderv(out, ord_c)
      out
    }

    CLAA1 <- finalize_claa(
      data.table::rbindlist(list(CLAA1_ann, CLAA1_bor), use.names = TRUE, fill = TRUE),
      if (!SEX) c("YEAR", "AGE") else c("YEAR", "SEX", "AGE"),
      if (!SEX) "AGE" else c("SEX", "AGE")
    )
    CLAA11 <- finalize_claa(
      data.table::rbindlist(list(CLAA11_ann, CLAA11_bor), use.names = TRUE, fill = TRUE),
      if (!SEX) c("YEAR", "GEAR", "AGE") else c("YEAR", "GEAR", "SEX", "AGE"),
      if (!SEX) {
        if (alk_by_gear) c("GEAR", "AGE") else "AGE"
      } else {
        if (alk_by_gear) c("GEAR", "SEX", "AGE") else c("SEX", "AGE")
      }
    )
  }

  list(
    age_single   = AF1,
    age_by_gear  = AF1.1,
    claa_single  = CLAA1,
    claa_by_gear = CLAA11
  )
}

#' Pull and Harmonize Raw Fishery Length, Catch, and Age Tables from Oracle
#'
#' Executes the optimized SQL queries against AFSC (`NORPAC` / `OBSINT`) and
#' AKFIN (`COUNCIL`) once and returns a reusable `fma_raw_data` object that can
#' be passed to [FMA_ISS()] via `raw_data` to evaluate alternative length bins,
#' `min_lengths`, `SEX`, `alk_borrow`, or `boot_n` settings without re-querying
#' Oracle over VPN.
#'
#' @inheritParams FMA_ISS
#' @return A named list (`class = "fma_raw_data"`) containing `all_length_dt`,
#'   `catch_dt`, `avwt_tables`, `age_dt`, and `species`.
#' @export
fma_pull_data <- function(
  species           = NULL,
  species_catch     = NULL,
  for_species_catch = NULL,
  sp_area           = NULL,
  ly                = NULL,
  PORT              = TRUE,
  AGE               = FALSE,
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

  ly_int <- as.integer(ly)
  region <- switch(
    sp_area,
    "AI"  = "BETWEEN 540 AND 544",
    "GOA" = "BETWEEN 600 AND 699",
    "BS"  = "BETWEEN 500 AND 539",
    stop("Unsupported sp_area '", sp_area, "'. Expected 'BS', 'GOA', or 'AI'.", call. = FALSE)
  )

  run_dt <- function(con, lines) {
    dt <- data.table::as.data.table(sql_run(con, lines))
    if (ncol(dt) > 0L) data.table::setnames(dt, toupper(names(dt)))
    dt
  }

  std_cols <- c("SPECIES", "YEAR", "GEAR", "AREA2", "AREA", "MONTH", "QUARTER",
                "CRUISE", "VES_AKR_ADFG", "VESSEL_UID", "HAUL_JOIN", "SEX", "LENGTH",
                "SUM_FREQUENCY", "EXTRAPOLATED_WEIGHT", "NUMB", "SOURCE")

  ## 1. At-sea Domestic + Foreign Observer Length & Species Composition
  Dspcomp <- data.table::data.table()
  if (ly_int >= 1990L) {
    lfreq <- readLines(resolve_sql_path("dom_length.sql", sql_dir), warn = FALSE)
    lfreq <- sql_filter(sql_precode = "IN", x = species, sql_code = lfreq, flag = "-- insert species")
    lfreq <- sql_add(x = region, sql_code = lfreq, flag = "-- insert region")
    lfreq <- sql_add(x = sprintf("< TO_DATE('%d-01-01', 'YYYY-MM-DD')", ly_int + 1L),
                     sql_code = lfreq, flag = "-- insert max_haul_date")
    Dspcomp <- run_dt(akfin_con, lfreq)
    if (nrow(Dspcomp) > 0L) {
      Dspcomp <- Dspcomp[EXTRAPOLATED_WEIGHT > 0 & NUMB > 0]
      Dspcomp[, `:=`(SOURCE = "DOMESTIC", YEAR = as.integer(YEAR), MONTH = as.integer(MONTH))]
    }
  }

  Flfreq <- readLines(resolve_sql_path("for_length.sql", sql_dir), warn = FALSE)
  Flfreq <- sql_filter(sql_precode = "IN", x = species, sql_code = Flfreq, flag = "-- insert species")
  Flfreq <- sql_add(x = region, sql_code = Flfreq, flag = "-- insert region")
  Flfreq <- sql_add(x = sprintf("<= %d", ly_int), sql_code = Flfreq, flag = "-- insert max_for_year")
  Fspcomp <- run_dt(afsc_con, Flfreq)
  if (nrow(Fspcomp) > 0L) {
    Fspcomp <- Fspcomp[EXTRAPOLATED_WEIGHT > 0 & NUMB > 0]
    Fspcomp[, `:=`(SOURCE = "FOREIGN", YEAR = as.integer(YEAR), MONTH = as.integer(MONTH))]
  }

  Tspcomp <- data.table::rbindlist(list(Fspcomp, Dspcomp), use.names = TRUE, fill = TRUE)
  Tspcomp <- Tspcomp[YEAR <= ly_int]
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

  OBS_DATA <- Tspcomp[, std_cols, with = FALSE]
  avwt_tables <- build_avewt_hierarchy(Tspcomp)

  ## 2. Port Observer Length Data across the 4 Historical Reporting Eras
  if (PORT) {
    port_parts <- list(OBS_DATA)

    # Era A (<= 1998)
    PAlfreq <- readLines(resolve_sql_path("dom_length_port_A.sql", sql_dir), warn = FALSE)
    PAlfreq <- sql_filter(sql_precode = "IN", x = species, sql_code = PAlfreq, flag = "-- insert species")
    PAlfreq <- sql_add(x = region, sql_code = PAlfreq, flag = "-- insert region")
    PAlfreq <- sql_add(x = sprintf("<= %d", min(1998L, ly_int)), sql_code = PAlfreq, flag = "-- insert max_pa_year")
    PAD <- run_dt(afsc_con, PAlfreq)
    if (nrow(PAD) > 0L) {
      PAD <- PAD[!is.na(EXTRAPOLATED_WEIGHT) & EXTRAPOLATED_WEIGHT > 0 & !is.na(GEAR)]
      if (nrow(PAD) > 0L) {
        PAD[, `:=`(YEAR = as.integer(YEAR), MONTH = as.integer(MONTH), AREA = as.numeric(AREA))]
        PAD <- PAD[YEAR <= 1998L & YEAR <= ly_int]
        PAD[, `:=`(QUARTER = (MONTH - 1L) %/% 3L + 1L, AREA2 = trunc(AREA / 10) * 10)]
        PAD[AREA2 == 500, AREA2 := 510]
        assign_avewt_inplace(PAD, avwt_tables)
        PAD[, `:=`(
          NUMB       = EXTRAPOLATED_WEIGHT / AVEWT,
          SOURCE     = "PORT_A",
          VESSEL_UID = paste0("PORT_A_V_", data.table::fifelse(!is.na(VES_AKR_ADFG), as.character(VES_AKR_ADFG), as.character(PERMIT)))
        )]
        port_parts[[length(port_parts) + 1L]] <- PAD[, std_cols, with = FALSE]
      }
    }

    # Fish Tickets (1999-2010 only, pre-collapsed in Oracle)
    if (ly_int >= 1999L) {
      PBftckt <- readLines(resolve_sql_path("fish_ticket.sql", sql_dir), warn = FALSE)
      PBftckt <- sql_filter(sql_precode = "IN", x = species_catch, sql_code = PBftckt, flag = "-- insert species")
      PBftckt <- sql_add(x = sprintf("<= %d", min(2010L, ly_int)), sql_code = PBftckt, flag = "-- insert max_ft_year")
      FT_RAW <- run_dt(akfin_con, PBftckt)

      if (nrow(FT_RAW) > 0L) {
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

        # Era B (1999-2007)
        PBlfreq <- readLines(resolve_sql_path("dom_length_port_B.sql", sql_dir), warn = FALSE)
        PBlfreq <- sql_filter(sql_precode = "IN", x = species, sql_code = PBlfreq, flag = "-- insert species")
        PBlfreq <- sql_add(x = region, sql_code = PBlfreq, flag = "-- insert region")
        PBlfreq <- sql_add(x = sprintf("<= %d", min(2007L, ly_int)), sql_code = PBlfreq, flag = "-- insert max_pb_year")
        PBL <- run_dt(afsc_con, PBlfreq)
        if (nrow(PBL) > 0L) {
          PBL[, `:=`(
            YEAR              = as.integer(YEAR),
            AREA              = as.numeric(AREA),
            DELIVERING_VESSEL = as.numeric(DELIVERING_VESSEL),
            DELIVERY_DATE     = as.character(as.Date(DELIVERY_DATE))
          )]
          PBL <- PBL[YEAR >= 1999L & YEAR <= 2007L & YEAR <= ly_int]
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
          if (nrow(PBCOMB) > 0L) {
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
            port_parts[[length(port_parts) + 1L]] <- PBCOMB[, std_cols, with = FALSE]
          }
        }

        # Era D (2008-2010)
        if (ly_int >= 2008L) {
          PDlfreq <- readLines(resolve_sql_path("dom_length_port_D.sql", sql_dir), warn = FALSE)
          PDlfreq <- sql_filter(sql_precode = "IN", x = species, sql_code = PDlfreq, flag = "-- insert species")
          PDlfreq <- sql_add(x = region, sql_code = PDlfreq, flag = "-- insert region")
          PDlfreq <- sql_add(x = sprintf("<= %d", min(2010L, ly_int)), sql_code = PDlfreq, flag = "-- insert max_pd_year")
          PDL <- run_dt(afsc_con, PDlfreq)
          if (nrow(PDL) > 0L) {
            PDL[, `:=`(
              YEAR              = as.integer(YEAR),
              AREA              = as.numeric(AREA),
              DELIVERING_VESSEL = as.numeric(DELIVERING_VESSEL),
              DELIVERY_DATE     = as.character(as.Date(DELIVERY_DATE))
            )]
            PDL <- PDL[YEAR >= 2008L & YEAR <= 2010L & YEAR <= ly_int]
            PDCOMB <- fuzzy_dates_dt(PDL, FT_BY_VES_DATE, ndays = 7L)[!is.na(TONS_LANDED)]
            if (nrow(PDCOMB) > 0L) {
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
              port_parts[[length(port_parts) + 1L]] <- PDCOMB[, std_cols, with = FALSE]
            }
          }
        }
      }
    }

    # Era C (2011-present, pre-aggregated in Oracle)
    if (ly_int >= 2011L) {
      PClfreq <- readLines(resolve_sql_path("dom_length_port_C.sql", sql_dir), warn = FALSE)
      PClfreq <- sql_filter(sql_precode = "IN", x = species, sql_code = PClfreq, flag = "-- insert species")
      PClfreq <- sql_filter(sql_precode = "IN", x = species_catch, sql_code = PClfreq, flag = "-- insert catch_species")
      PClfreq <- sql_add(x = region, sql_code = PClfreq, flag = "-- insert region")
      PClfreq <- sql_add(x = sprintf("<= %d", ly_int), sql_code = PClfreq, flag = "-- insert max_pc_year")
      PCD <- run_dt(afsc_con, PClfreq)
      if (nrow(PCD) > 0L) {
        PCD <- PCD[!is.na(TONS_LANDED) & TONS_LANDED > 0]
        if (nrow(PCD) > 0L) {
          PCD[, `:=`(YEAR = as.integer(YEAR), MONTH = as.integer(MONTH), AREA = as.numeric(AREA))]
          PCD <- PCD[YEAR >= 2011L & YEAR <= ly_int]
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
          port_parts[[length(port_parts) + 1L]] <- PCD[, std_cols, with = FALSE]
        }
      }
    }

    ALL_DATA <- data.table::rbindlist(port_parts, use.names = TRUE, fill = TRUE)
  } else {
    ALL_DATA <- OBS_DATA
  }

  ## 3. Blend / Catch-Accounting Total Fishery Catch (Domestic + Foreign)
  catch_q <- readLines(resolve_sql_path("dom_catch.sql", sql_dir), warn = FALSE)
  catch_q <- sql_add(x = sprintf("<= %d", ly_int), sql_code = catch_q, flag = "-- insert year")
  catch_q <- sql_filter(sql_precode = "IN", x = species_catch, sql_code = catch_q, flag = "-- insert species_catch")
  catch_q <- sql_filter(sql_precode = "IN", x = sp_area, sql_code = catch_q, flag = "-- insert subarea")
  CATCH <- run_dt(akfin_con, catch_q)

  foreign_catch_area <- switch(
    sp_area,
    "BS"  = "LIKE '%BERING%'",
    "AI"  = "LIKE '%ALEUTIANS%'",
    "GOA" = "IN ('KODIAK','YAKUTAT', 'SHUMAGIN','S.E. ALASKA', 'SHELIKOF STR.','CHIRIKOF')"
  )
  fcatch_q <- readLines(resolve_sql_path("for_catch.sql", sql_dir), warn = FALSE)
  fcatch_q <- sql_filter(sql_precode = "IN", x = for_species_catch, sql_code = fcatch_q, flag = "-- insert species_catch")
  fcatch_q <- sql_add(x = foreign_catch_area, sql_code = fcatch_q, flag = "-- insert subarea")
  fcatch_q <- sql_add(x = sprintf("<= %d", ly_int), sql_code = fcatch_q, flag = "-- insert max_fc_year")
  FCATCH <- run_dt(afsc_con, fcatch_q)
  if (nrow(FCATCH) > 0L) {
    FCATCH[, AREA := as.numeric(AREA)]
    FCATCH[AREA < 100, AREA := AREA * 10]
  }

  CATCH_ALL <- data.table::rbindlist(list(FCATCH, CATCH), use.names = TRUE, fill = TRUE)
  CATCH_ALL <- CATCH_ALL[as.integer(YEAR) <= ly_int]

  ## 4. Optional Observer Fishery Age Pull (Domestic + Foreign)
  AGE_ALL <- NULL
  if (AGE) {
    dage_q <- readLines(resolve_sql_path("dom_age.sql", sql_dir), warn = FALSE)
    dage_q <- sql_add(x = region, sql_code = dage_q, flag = "-- insert region")
    dage_q <- sql_filter(sql_precode = "IN", x = species, sql_code = dage_q, flag = "-- insert species")
    dage_q <- sql_add(x = sprintf("<= %d", ly_int), sql_code = dage_q, flag = "-- insert max_age_year")
    DAGE <- run_dt(akfin_con, dage_q)
    if (nrow(DAGE) > 0L) {
      DAGE <- DAGE[as.integer(YEAR) <= ly_int]
      if (!PORT) DAGE <- DAGE[!startsWith(as.character(HAUL_JOIN), "P")]
    }

    fage_q <- readLines(resolve_sql_path("for_age.sql", sql_dir), warn = FALSE)
    fage_q <- sql_add(x = region, sql_code = fage_q, flag = "-- insert region")
    fage_q <- sql_filter(sql_precode = "IN", x = species, sql_code = fage_q, flag = "-- insert species")
    fage_q <- sql_add(x = sprintf("<= %d", ly_int), sql_code = fage_q, flag = "-- insert max_fage_year")
    FAGE <- run_dt(afsc_con, fage_q)
    if (nrow(FAGE) > 0L) FAGE <- FAGE[as.integer(YEAR) <= ly_int]

    AGE_ALL <- data.table::rbindlist(list(FAGE, DAGE), use.names = TRUE, fill = TRUE)
  }

  structure(
    list(
      all_length_dt = ALL_DATA,
      catch_dt      = CATCH_ALL,
      avwt_tables   = avwt_tables,
      age_dt        = AGE_ALL,
      species       = species
    ),
    class = "fma_raw_data"
  )
}

#' Pull and Compute Catch-Weighted Fishery Length and Age Compositions
#'
#' Queries AFSC (`NORPAC` / `OBSINT`) and AKFIN (`COUNCIL`) Oracle databases (or
#' reuses a pre-fetched `raw_data` object from [fma_pull_data()]) to construct
#' catch-representative domestic + foreign fishery length compositions, optional
#' hierarchical Age-Length Key (ALK) marginal age compositions, and 3-stage
#' hierarchical bootstrap Input Sample Sizes (`BootESS`) for single-fleet and
#' multi-gear (`TRW`, `HAL`, `POT`) Stock Synthesis assessment models.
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
#' @param raw_data Optional pre-fetched `fma_raw_data` list returned by
#'   [fma_pull_data()]. When supplied, skips all Oracle SQL queries and runs in
#'   memory immediately.
#'
#' @inherit compute_catch_compositions return references
#' @export
#' @examples
#' \dontrun{
#' Sys.setenv(FMA_DATA_MODE = "confidential")
#' afsc  <- fma_connect_afsc()
#' akfin <- fma_connect_akfin()
#'
#' # Pull from Oracle once, then run or sensitivity-test in seconds:
#' raw <- fma_pull_data(202, "PCOD", "PACIFIC COD", "BS", ly = 2024,
#'                      PORT = TRUE, AGE = TRUE, afsc_con = afsc, akfin_con = akfin)
#' comp <- FMA_ISS(raw_data = raw, SEX = FALSE, min_lengths = 10L,
#'                 len_bins = seq(0.5, 119.5, 1), AGE = TRUE, boot_ess = TRUE)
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
  alk_borrow        = c("none", "ialk", "pool"),
  min_ages          = 1L,
  ialk_smooth_sd    = 1.5,
  ialk_max_iter     = 200L,
  ialk_tol          = 1e-7,
  conditional       = c("none", "caal", "claa", "both"),
  min_cond_samp     = 1L,
  boot_ess          = TRUE,
  boot_n            = 500L,
  boot_seed         = NULL,
  default_deff      = 3.0,
  afsc_con          = NULL,
  akfin_con         = NULL,
  sql_dir           = NULL,
  raw_data          = NULL
) {
  cond_norm <- normalize_conditional(conditional)
  if (cond_norm != "none" && !isTRUE(AGE)) AGE <- TRUE

  if (is.null(raw_data)) {
    caller_env <- parent.frame()
    if (is.null(species))           species           <- get0("fsh_sp_str",   envir = caller_env)
    if (is.null(species_catch))     species_catch     <- get0("fsh_sp_label", envir = caller_env)
    if (is.null(for_species_catch)) for_species_catch <- get0("for_sp_label", envir = caller_env)
    if (is.null(sp_area))           sp_area           <- get0("fsh_sp_area",  envir = caller_env)
    if (is.null(ly))                ly                <- get0("final_year",   envir = caller_env)
    if (is.null(afsc_con))          afsc_con          <- get0("afsc",         envir = caller_env)
    if (is.null(akfin_con))         akfin_con         <- get0("akfin",        envir = caller_env)

    raw_data <- fma_pull_data(
      species           = species,
      species_catch     = species_catch,
      for_species_catch = for_species_catch,
      sp_area           = sp_area,
      ly                = ly,
      PORT              = PORT,
      AGE               = AGE,
      afsc_con          = afsc_con,
      akfin_con         = akfin_con,
      sql_dir           = sql_dir
    )
  } else {
    if (is.null(species)) species <- raw_data$species
  }

  compute_catch_compositions(
    all_length_dt  = raw_data$all_length_dt,
    catch_dt       = raw_data$catch_dt,
    avwt_tables    = raw_data$avwt_tables,
    species        = species,
    SEX            = SEX,
    min_lengths    = min_lengths,
    len_bins       = len_bins,
    AGE            = AGE,
    age_dt         = raw_data$age_dt,
    min_age        = min_age,
    max_age        = max_age,
    alk_by_gear    = alk_by_gear,
    alk_borrow     = alk_borrow,
    min_ages       = min_ages,
    ialk_smooth_sd = ialk_smooth_sd,
    ialk_max_iter  = ialk_max_iter,
    ialk_tol       = ialk_tol,
    conditional    = cond_norm,
    min_cond_samp  = min_cond_samp,
    boot_ess       = boot_ess,
    boot_n         = boot_n,
    boot_seed      = boot_seed,
    default_deff   = default_deff
  )
}

#' Summarize Stock Assessment QA Diagnostics from FMA Composition Output
#'
#' Extracts and computes annual and gear-specific stock assessment quality
#' assurance (QA) diagnostics from the output of [FMA_ISS()] or
#' [compute_catch_compositions()], including:
#' \enumerate{
#'   \item Harmonic-Mean vs. Variance-Ratio consistency (`ESS_RATIO = BootESS / BootESS_VR`),
#'   \item Realized cluster Design Effect (`DEFF_REALIZED = NSAMP / BootESS`) and
#'     Effective Fish per Haul (`ESS_PER_HAUL = BootESS / NHAUL`),
#'   \item Age-vs-Length precision bottleneck (`AGE_TO_LEN_ESS = BootESS_AGE / BootESS_LEN`),
#'   \item Monte Carlo convergence precision (`BootESS_MC_CV`),
#'   \item Catch-weighting vs. raw observer sample shift (`MEAN_LEN_SHIFT`, `TVD_WT`)
#'     and average-weight imputation tier audit (`AVEWT_EXACT_PROP`, `AVEWT_GEAR_PROP`),
#'   \item Bootstrap bias vs. variance decomposition (`MAX_ABS_BIAS = max(|BOOT_MEAN - FREQ|)`).
#' }
#'
#' @param comp Output list returned by [FMA_ISS()] or [compute_catch_compositions()]
#'   (supports both `AGE = FALSE` 2-element lists and `AGE = TRUE` named lists).
#'
#' @return A named list (`class = c("fma_diagnostics", "list")`) containing:
#'   * `length_qa`: Annual single-fleet length QA `data.table` (`YEAR`, `NSAMP`,
#'     `NHAUL`, `NVESSEL`, `NSTRATA`, `BootESS`, `BootESS_VR`, `ESS_RATIO`,
#'     `BootESS_MC_CV`, `DEFF_REALIZED`, `ESS_PER_HAUL`, `MAX_ABS_BIAS`,
#'     `TOTAL_CATCH_TONS`, `COVERED_CATCH_PROP`, `CATCH_PROP_IN_V1`,
#'     `AVEWT_EXACT_PROP`, `AVEWT_GEAR_PROP`, `MEAN_LEN_WT`, `MEAN_LEN_RAW`,
#'     `MEAN_LEN_SHIFT`, `TVD_WT`, `QA_FLAG`).
#'   * `gear_length_qa`: Gear-specific length QA `data.table` (`YEAR`, `GEAR`, ...).
#'   * `age_qa`: Annual single-fleet age QA `data.table` when age compositions
#'     are present (`YEAR`, `ALK_METHOD`, `NSAMP_AGE`, `NHAUL_AGE`, `NVESSEL_AGE`,
#'     `ALK_EXACT_COV`, `BootESS_AGE`, `BootESS_AGE_VR`, `AGE_ESS_RATIO`,
#'     `BootESS_AGE_MC_CV`, `DEFF_AGE_REALIZED`, `BootESS_LEN`, `AGE_TO_LEN_ESS`,
#'     `BOTTLENECK`, `MEAN_AGE`, `BOOT_MEAN_AGE`, `MAX_ABS_BIAS`, `QA_FLAG`), or
#'     `NULL` when `AGE = FALSE`.
#' @export
fma_diagnose <- function(comp) {
  if (!is.list(comp) || length(comp) < 2L) {
    stop("`comp` must be a composition output list from FMA_ISS() or compute_catch_compositions().", call. = FALSE)
  }

  has_named <- !is.null(names(comp)) && "length_single" %in% names(comp)
  lf1   <- data.table::as.data.table(if (has_named) comp$length_single  else comp[[1L]])
  lf1.1 <- data.table::as.data.table(if (has_named) comp$length_by_gear else comp[[2L]])
  ccov  <- if (has_named) comp$catch_coverage else attr(comp, "catch_coverage")
  af1   <- if (has_named && !is.null(comp$age_single)) data.table::as.data.table(comp$age_single) else NULL

  has_sex_lf <- "SEX" %in% names(lf1)

  # 1. Annual Single-Fleet Length QA
  if (!has_sex_lf) {
    l_samp <- lf1[, .(
      NSAMP   = NSAMP[1L],
      NHAUL   = NHAUL[1L],
      NVESSEL = NVESSEL[1L],
      NSTRATA = NSTRATA[1L]
    ), by = .(YEAR)]
  } else {
    l_sex <- unique(lf1[, .(YEAR, SEX, NSAMP, NHAUL, NVESSEL, NSTRATA)])
    l_samp <- l_sex[, .(
      NSAMP   = sum(NSAMP, na.rm = TRUE),
      NHAUL   = max(NHAUL, na.rm = TRUE),
      NVESSEL = max(NVESSEL, na.rm = TRUE),
      NSTRATA = max(NSTRATA, na.rm = TRUE)
    ), by = .(YEAR)]
  }

  l_boot <- lf1[, .(
    BootESS       = BootESS[1L],
    BootESS_VR    = BootESS_VR[1L],
    BootESS_MC_CV = if ("BootESS_MC_CV" %in% names(lf1)) BootESS_MC_CV[1L] else NA_real_,
    MAX_ABS_BIAS  = if ("BOOT_MEAN" %in% names(lf1) && !all(is.na(BOOT_MEAN))) {
      max(abs(BOOT_MEAN - FREQ), na.rm = TRUE)
    } else {
      NA_real_
    },
    MEAN_LEN_BIN  = sum(FREQ * LENGTH)
  ), by = .(YEAR)]

  length_qa <- merge(l_samp, l_boot, by = "YEAR", all.x = TRUE)
  length_qa[, `:=`(
    ESS_RATIO     = BootESS / BootESS_VR,
    DEFF_REALIZED = data.table::fifelse(!is.na(BootESS) & BootESS > 0, NSAMP / BootESS, NA_real_),
    ESS_PER_HAUL  = data.table::fifelse(!is.na(BootESS) & NHAUL > 0, BootESS / NHAUL, NA_real_)
  )]

  if (!is.null(ccov) && nrow(ccov) > 0L) {
    ccov_dt <- data.table::as.data.table(ccov)
    keep_cc <- intersect(
      c("YEAR", "TOTAL_CATCH_TONS", "COVERED_CATCH_PROP", "CATCH_PROP_IN_V1",
        "AVEWT_EXACT_PROP", "AVEWT_GEAR_PROP", "MEAN_LEN_WT", "MEAN_LEN_RAW",
        "MEAN_LEN_SHIFT", "TVD_WT"),
      names(ccov_dt)
    )
    length_qa <- merge(length_qa, ccov_dt[, ..keep_cc], by = "YEAR", all.x = TRUE)
  }
  if (!"MEAN_LEN_WT" %in% names(length_qa)) {
    length_qa[, MEAN_LEN_WT := MEAN_LEN_BIN]
  }
  length_qa[, MEAN_LEN_BIN := NULL]

  build_len_flags <- function(dt) {
    n <- nrow(dt)
    out <- character(n)
    cov_v  <- if ("COVERED_CATCH_PROP" %in% names(dt)) dt$COVERED_CATCH_PROP else rep(NA_real_, n)
    gear_v <- if ("AVEWT_GEAR_PROP" %in% names(dt))    dt$AVEWT_GEAR_PROP    else rep(NA_real_, n)
    rat_v  <- dt$ESS_RATIO
    cv_v   <- dt$BootESS_MC_CV
    bias_v <- dt$MAX_ABS_BIAS
    for (i in seq_len(n)) {
      fl <- character(0)
      if (!is.na(cov_v[i])  && cov_v[i] < 0.70)                     fl <- c(fl, "LOW_CATCH_COV(<70%)")
      if (!is.na(gear_v[i]) && gear_v[i] < 0.80)                    fl <- c(fl, "CROSS_GEAR_AVEWT(>20%)")
      if (!is.na(rat_v[i])  && (rat_v[i] < 0.70 || rat_v[i] > 1.35)) fl <- c(fl, "ESS_HM_VR_DIVERGENCE")
      if (!is.na(cv_v[i])   && cv_v[i] > 0.10)                      fl <- c(fl, "HIGH_MC_NOISE(CV>10%)")
      if (!is.na(bias_v[i]) && bias_v[i] > 0.02)                    fl <- c(fl, "BOOT_BIAS(>0.02)")
      out[i] <- if (length(fl) == 0L) "OK" else paste(fl, collapse = "; ")
    }
    out
  }
  length_qa[, QA_FLAG := build_len_flags(length_qa)]
  data.table::setorder(length_qa, YEAR)

  # 2. Gear-Specific Length QA
  if (nrow(lf1.1) > 0L) {
    if (!"SEX" %in% names(lf1.1)) {
      g_samp <- lf1.1[, .(
        NSAMP   = NSAMP[1L],
        NHAUL   = NHAUL[1L],
        NVESSEL = NVESSEL[1L],
        NSTRATA = NSTRATA[1L]
      ), by = .(YEAR, GEAR)]
    } else {
      g_sex <- unique(lf1.1[, .(YEAR, GEAR, SEX, NSAMP, NHAUL, NVESSEL, NSTRATA)])
      g_samp <- g_sex[, .(
        NSAMP   = sum(NSAMP, na.rm = TRUE),
        NHAUL   = max(NHAUL, na.rm = TRUE),
        NVESSEL = max(NVESSEL, na.rm = TRUE),
        NSTRATA = max(NVESSEL, na.rm = TRUE)
      ), by = .(YEAR, GEAR)]
    }
    g_boot <- lf1.1[, .(
      BootESS       = BootESS[1L],
      BootESS_VR    = BootESS_VR[1L],
      BootESS_MC_CV = if ("BootESS_MC_CV" %in% names(lf1.1)) BootESS_MC_CV[1L] else NA_real_,
      MAX_ABS_BIAS  = if ("BOOT_MEAN" %in% names(lf1.1) && !all(is.na(BOOT_MEAN))) {
        max(abs(BOOT_MEAN - FREQ), na.rm = TRUE)
      } else {
        NA_real_
      },
      MEAN_LEN_WT   = sum(FREQ * LENGTH)
    ), by = .(YEAR, GEAR)]
    gear_length_qa <- merge(g_samp, g_boot, by = c("YEAR", "GEAR"), all.x = TRUE)
    gear_length_qa[, `:=`(
      ESS_RATIO     = BootESS / BootESS_VR,
      DEFF_REALIZED = data.table::fifelse(!is.na(BootESS) & BootESS > 0, NSAMP / BootESS, NA_real_),
      ESS_PER_HAUL  = data.table::fifelse(!is.na(BootESS) & NHAUL > 0, BootESS / NHAUL, NA_real_)
    )]
    data.table::setorder(gear_length_qa, YEAR, GEAR)
  } else {
    gear_length_qa <- data.table::data.table()
  }

  # 3. Annual Single-Fleet Age QA (when AGE = TRUE and age_single is non-empty)
  age_qa <- NULL
  if (!is.null(af1) && nrow(af1) > 0L) {
    has_sex_af <- "SEX" %in% names(af1)
    if (!has_sex_af) {
      a_samp <- af1[, .(
        ALK_METHOD    = if ("ALK_METHOD" %in% names(af1)) ALK_METHOD[1L] else "annual",
        NSAMP_AGE     = NSAMP_AGE[1L],
        NHAUL_AGE     = NHAUL_AGE[1L],
        NVESSEL_AGE   = NVESSEL_AGE[1L],
        ALK_EXACT_COV = if ("ALK_EXACT_COV" %in% names(af1)) ALK_EXACT_COV[1L] else NA_real_
      ), by = .(YEAR)]
    } else {
      a_sex <- unique(af1[, intersect(
        c("YEAR", "SEX", "ALK_METHOD", "NSAMP_AGE", "NHAUL_AGE", "NVESSEL_AGE", "ALK_EXACT_COV"),
        names(af1)
      ), with = FALSE])
      a_samp <- a_sex[, .(
        ALK_METHOD    = if ("ALK_METHOD" %in% names(a_sex)) ALK_METHOD[1L] else "annual",
        NSAMP_AGE     = sum(NSAMP_AGE, na.rm = TRUE),
        NHAUL_AGE     = max(NHAUL_AGE, na.rm = TRUE),
        NVESSEL_AGE   = max(NVESSEL_AGE, na.rm = TRUE),
        ALK_EXACT_COV = if ("ALK_EXACT_COV" %in% names(a_sex) && !all(is.na(ALK_EXACT_COV))) {
          mean(ALK_EXACT_COV, na.rm = TRUE)
        } else {
          NA_real_
        }
      ), by = .(YEAR)]
    }

    a_boot <- af1[, .(
      BootESS_AGE       = BootESS[1L],
      BootESS_AGE_VR    = BootESS_VR[1L],
      BootESS_AGE_MC_CV = if ("BootESS_MC_CV" %in% names(af1)) BootESS_MC_CV[1L] else NA_real_,
      MEAN_AGE          = sum(FREQ * AGE),
      BOOT_MEAN_AGE     = if ("BOOT_MEAN" %in% names(af1) && !all(is.na(BOOT_MEAN))) {
        sum(BOOT_MEAN * AGE)
      } else {
        NA_real_
      },
      MAX_ABS_BIAS      = if ("BOOT_MEAN" %in% names(af1) && !all(is.na(BOOT_MEAN))) {
        max(abs(BOOT_MEAN - FREQ), na.rm = TRUE)
      } else {
        NA_real_
      }
    ), by = .(YEAR)]

    age_qa <- merge(a_samp, a_boot, by = "YEAR", all.x = TRUE)
    age_qa <- merge(age_qa, length_qa[, .(YEAR, BootESS_LEN = BootESS)], by = "YEAR", all.x = TRUE)
    age_qa[, `:=`(
      AGE_ESS_RATIO     = BootESS_AGE / BootESS_AGE_VR,
      DEFF_AGE_REALIZED = data.table::fifelse(
        NSAMP_AGE > 0 & !is.na(BootESS_AGE) & BootESS_AGE > 0,
        NSAMP_AGE / BootESS_AGE,
        NA_real_
      ),
      AGE_TO_LEN_ESS    = data.table::fifelse(
        !is.na(BootESS_AGE) & !is.na(BootESS_LEN) & BootESS_LEN > 0,
        BootESS_AGE / BootESS_LEN,
        NA_real_
      )
    )]
    age_qa[, BOTTLENECK := data.table::fcase(
      is.na(AGE_TO_LEN_ESS),   NA_character_,
      AGE_TO_LEN_ESS < 0.50,   "OTOLITH_SAMPLING",
      AGE_TO_LEN_ESS > 0.90,   "LENGTH_CLUSTERING",
      default = "BALANCED"
    )]

    build_age_flags <- function(dt) {
      n <- nrow(dt)
      out <- character(n)
      for (i in seq_len(n)) {
        fl <- character(0)
        if (!is.na(dt$ALK_METHOD[i]) && dt$ALK_METHOD[i] != "annual") {
          fl <- c(fl, paste0("BORROWED_ALK(", dt$ALK_METHOD[i], ")"))
        }
        if (!is.na(dt$ALK_EXACT_COV[i]) && dt$ALK_EXACT_COV[i] < 0.85) {
          fl <- c(fl, "LOW_EXACT_ALK(<85%)")
        }
        if (!is.na(dt$AGE_ESS_RATIO[i]) && (dt$AGE_ESS_RATIO[i] < 0.65 || dt$AGE_ESS_RATIO[i] > 1.40)) {
          fl <- c(fl, "AGE_HM_VR_DIVERGENCE")
        }
        if (!is.na(dt$BootESS_AGE_MC_CV[i]) && dt$BootESS_AGE_MC_CV[i] > 0.10) {
          fl <- c(fl, "HIGH_MC_NOISE(CV>10%)")
        }
        if (!is.na(dt$MAX_ABS_BIAS[i]) && dt$MAX_ABS_BIAS[i] > 0.02) {
          fl <- c(fl, "AGE_BOOT_BIAS(>0.02)")
        }
        out[i] <- if (length(fl) == 0L) "OK" else paste(fl, collapse = "; ")
      }
      out
    }
    age_qa[, QA_FLAG := build_age_flags(age_qa)]
    data.table::setcolorder(
      age_qa,
      c("YEAR", "ALK_METHOD", "NSAMP_AGE", "NHAUL_AGE", "NVESSEL_AGE", "ALK_EXACT_COV",
        "BootESS_AGE", "BootESS_AGE_VR", "AGE_ESS_RATIO", "BootESS_AGE_MC_CV",
        "DEFF_AGE_REALIZED", "BootESS_LEN", "AGE_TO_LEN_ESS", "BOTTLENECK",
        "MEAN_AGE", "BOOT_MEAN_AGE", "MAX_ABS_BIAS", "QA_FLAG")
    )
    data.table::setorder(age_qa, YEAR)
  }

  # 4. Optional Conditional Age-at-Length (CAAL) QA (`$caal_qa`)
  caal_qa <- NULL
  caal1 <- if (has_named && !is.null(comp$caal_single)) data.table::as.data.table(comp$caal_single) else NULL
  if (!is.null(caal1) && nrow(caal1) > 0L) {
    sl_cols <- intersect(c("YEAR", "SEX", "LENGTH"), names(caal1))
    c_sl <- caal1[, .(
      NSAMP_BIN     = NSAMP_BIN[1L],
      NVESSEL_BIN   = NVESSEL_BIN[1L],
      BootESS       = BootESS[1L],
      BootESS_VR    = BootESS_VR[1L],
      BOOT_POS_PROP = if ("BOOT_POS_PROP" %in% names(caal1)) BOOT_POS_PROP[1L] else NA_real_,
      SL_BIAS       = if ("BOOT_MEAN" %in% names(caal1) && !all(is.na(BOOT_MEAN))) {
        max(abs(BOOT_MEAN - FREQ), na.rm = TRUE)
      } else {
        NA_real_
      }
    ), by = sl_cols]

    caal_qa <- c_sl[, .(
      N_LBINS            = .N,
      NSAMP_CAAL         = sum(NSAMP_BIN),
      TOTAL_BootESS_CAAL = sum(BootESS),
      TOTAL_BootESS_VR   = sum(BootESS_VR),
      CAAL_ESS_RATIO     = sum(BootESS) / sum(BootESS_VR),
      DEFF_CAAL          = data.table::fifelse(
        !all(is.na(BootESS)) && sum(BootESS, na.rm = TRUE) > 0,
        sum(NSAMP_BIN) / sum(BootESS, na.rm = TRUE),
        NA_real_
      ),
      MEAN_BootESS_BIN   = mean(BootESS),
      PROP_V1_BINS       = mean(NVESSEL_BIN == 1L),
      MEAN_POS_PROP      = mean(BOOT_POS_PROP),
      MAX_ABS_BIAS       = if (all(is.na(SL_BIAS))) NA_real_ else max(SL_BIAS, na.rm = TRUE)
    ), by = .(YEAR)]

    build_caal_flags <- function(dt) {
      n <- nrow(dt)
      out <- character(n)
      for (i in seq_len(n)) {
        fl <- character(0)
        if (!is.na(dt$DEFF_CAAL[i]) && dt$DEFF_CAAL[i] > 3.0) fl <- c(fl, "HIGH_CAAL_CLUSTERING(DEFF>3)")
        if (!is.na(dt$PROP_V1_BINS[i]) && dt$PROP_V1_BINS[i] > 0.50) fl <- c(fl, "HIGH_SINGLE_VESSEL_BINS(>50%)")
        if (!is.na(dt$MEAN_POS_PROP[i]) && dt$MEAN_POS_PROP[i] < 0.70) fl <- c(fl, "SPARSE_BIN_COVERAGE(<70%)")
        if (!is.na(dt$MAX_ABS_BIAS[i]) && dt$MAX_ABS_BIAS[i] > 0.05) fl <- c(fl, "CAAL_BOOT_BIAS(>0.05)")
        out[i] <- if (length(fl) == 0L) "OK" else paste(fl, collapse = "; ")
      }
      out
    }
    caal_qa[, QA_FLAG := build_caal_flags(caal_qa)]
    data.table::setorder(caal_qa, YEAR)
  }

  # 5. Optional Catch-Weighted Conditional Length-at-Age (CLAA) QA (`$claa_qa`)
  claa_qa <- NULL
  claa1 <- if (has_named && !is.null(comp$claa_single)) data.table::as.data.table(comp$claa_single) else NULL
  if (!is.null(claa1) && nrow(claa1) > 0L) {
    sl_cols_l <- intersect(c("YEAR", "SEX", "AGE"), names(claa1))
    l_sl <- claa1[, .(
      ALK_METHOD      = ALK_METHOD[1L],
      NSAMP_AGE_CLASS = NSAMP_AGE_CLASS[1L],
      BootESS         = BootESS[1L],
      BootESS_MC_CV   = BootESS_MC_CV[1L],
      SL_BIAS         = if ("BOOT_MEAN" %in% names(claa1) && !all(is.na(BOOT_MEAN))) {
        max(abs(BOOT_MEAN - FREQ), na.rm = TRUE)
      } else {
        NA_real_
      }
    ), by = sl_cols_l]

    claa_qa <- l_sl[, .(
      ALK_METHOD          = ALK_METHOD[1L],
      N_AGES              = .N,
      NSAMP_CLAA          = sum(NSAMP_AGE_CLASS),
      MEDIAN_BootESS_CLAA = stats::median(BootESS),
      MIN_BootESS_CLAA    = min(BootESS),
      MEAN_MC_CV          = if (all(is.na(BootESS_MC_CV))) NA_real_ else mean(BootESS_MC_CV, na.rm = TRUE),
      MAX_ABS_BIAS        = if (all(is.na(SL_BIAS))) NA_real_ else max(SL_BIAS, na.rm = TRUE)
    ), by = .(YEAR)]

    build_claa_flags <- function(dt) {
      n <- nrow(dt)
      out <- character(n)
      for (i in seq_len(n)) {
        fl <- character(0)
        if (!is.na(dt$ALK_METHOD[i]) && dt$ALK_METHOD[i] != "annual") {
          fl <- c(fl, paste0("BORROWED_ALK(", dt$ALK_METHOD[i], ")"))
        }
        if (!is.na(dt$MEAN_MC_CV[i]) && dt$MEAN_MC_CV[i] > 0.10) fl <- c(fl, "HIGH_MC_NOISE(CV>10%)")
        if (!is.na(dt$MAX_ABS_BIAS[i]) && dt$MAX_ABS_BIAS[i] > 0.03) fl <- c(fl, "CLAA_BOOT_BIAS(>0.03)")
        out[i] <- if (length(fl) == 0L) "OK" else paste(fl, collapse = "; ")
      }
      out
    }
    claa_qa[, QA_FLAG := build_claa_flags(claa_qa)]
    data.table::setorder(claa_qa, YEAR)
  }

  out_diag <- list(
    length_qa      = length_qa,
    gear_length_qa = gear_length_qa,
    age_qa         = age_qa
  )
  if (!is.null(caal_qa)) out_diag$caal_qa <- caal_qa
  if (!is.null(claa_qa)) out_diag$claa_qa <- claa_qa

  structure(out_diag, class = c("fma_diagnostics", "list"))
}

#' Plot 6-Panel Stock Assessment QA Diagnostic Dashboard
#'
#' Renders a self-contained 6-panel visual quality assurance (QA) dashboard directly
#' from any [FMA_ISS()] or [compute_catch_compositions()] output object (`AGE = TRUE`
#' or `AGE = FALSE`, sexed or unsexed, short or multi-decade time series):
#' \enumerate{
#'   \item **Panel A**: Catch-weighted `FREQ` + 95% bootstrap envelope vs. unweighted
#'     raw observer `FREQ_RAW` in `focus_year` (annotated with `TVD_WT` and `MEAN_LEN_SHIFT`).
#'   \item **Panel B**: Realized cluster Design Effect (`DEFF_REALIZED = NSAMP / BootESS`)
#'     across years (log scale, highlighting years with `DEFF > 40`).
#'   \item **Panel C**: Cohort-tracking `YEAR x AGE` bubble plot color-coded by `ALK_METHOD`
#'     (`"annual"`, `"ialk"`, `"pool"`), or Catch Coverage & `AVEWT` Gear-Tier audit
#'     when `AGE = FALSE`.
#'   \item **Panel D**: Length vs. Coupled Age `BootESS` (`+/- 2 MC SE`) and precision
#'     bottleneck regime (`BOTTLENECK`), or `BootESS` vs. `BootESS_VR` & `NHAUL`
#'     when `AGE = FALSE`.
#'   \item **Panel E**: Focal age composition + 95% bootstrap CI in `age_focus_year`
#'     (defaults to the lowest-`BootESS` age year), or By-Gear length compositions
#'     in `focus_year` when `AGE = FALSE`.
#'   \item **Panel F**: Annual catch-weighted (`MEAN_LEN_WT`) vs. raw unweighted
#'     (`MEAN_LEN_RAW`) mean length trajectory across all years.
#' }
#'
#' @param comp Composition output list returned by [FMA_ISS()] or
#'   [compute_catch_compositions()].
#' @param focus_year Optional integer year for Panel A (defaults to the year
#'   with the largest catch-reweighting shift `TVD_WT`, or the terminal year).
#' @param age_focus_year Optional integer year for Panel E when `AGE = TRUE`
#'   (defaults to the year with the smallest `BootESS_AGE`, highlighting the
#'   most uncertain / sparse-otolith year).
#' @param title Optional overall dashboard title drawn in the outer top margin.
#' @param save_path Optional file path ending in `.png` or `.pdf`. When `NULL`
#'   (default), plots to the active graphics device; when supplied, saves the
#'   dashboard to disk and closes the file device cleanly.
#' @param width Numeric figure width in inches when `save_path` is used (default `11`).
#' @param height Numeric figure height in inches when `save_path` is used (default `10.2`).
#' @param dpi Integer resolution (dots per inch) for `.png` output (default `150L`).
#'
#' @return Invisibly returns the [fma_diagnose()] `fma_diagnostics` list for `comp`.
#' @export
#' @examples
#' \dontrun{
#' qa <- fma_plot_diagnostics(pcod_comp, title = "BS Pacific Cod Fishery QA")
#' fma_plot_diagnostics(pcod_comp, save_path = "outputs/confidential/pcod_qa.png")
#' }
fma_plot_diagnostics <- function(
  comp,
  focus_year     = NULL,
  age_focus_year = NULL,
  title          = NULL,
  save_path      = NULL,
  width          = 11,
  height         = 10.2,
  dpi            = 150L
) {
  if (inherits(comp, "fma_diagnostics")) {
    stop(
      "Pass the composition output `comp` from FMA_ISS() or compute_catch_compositions() ",
      "(rather than `fma_diagnose(comp)`) to fma_plot_diagnostics().",
      call. = FALSE
    )
  }

  qa <- fma_diagnose(comp)
  has_named <- !is.null(names(comp)) && "length_single" %in% names(comp)
  lf1   <- data.table::as.data.table(if (has_named) comp$length_single  else comp[[1L]])
  lf1.1 <- data.table::as.data.table(if (has_named) comp$length_by_gear else comp[[2L]])
  af1   <- if (has_named && !is.null(comp$age_single)) data.table::as.data.table(comp$age_single) else NULL

  lqa <- qa$length_qa
  aqa <- qa$age_qa
  has_age  <- !is.null(af1) && nrow(af1) > 0L && !is.null(aqa) && nrow(aqa) > 0L
  has_boot <- "BootESS" %in% names(lqa) && any(!is.na(lqa$BootESS) & lqa$BootESS > 0)

  if (!is.null(focus_year)) {
    focus_year <- as.integer(focus_year[[1L]])
    if (!focus_year %in% lqa$YEAR) {
      stop("`focus_year = ", focus_year, "` not found in `comp`. Available years: ",
           paste(lqa$YEAR, collapse = ", "), call. = FALSE)
    }
  } else if ("TVD_WT" %in% names(lqa) && any(!is.na(lqa$TVD_WT))) {
    focus_year <- lqa$YEAR[which.max(ifelse(is.na(lqa$TVD_WT), -1.0, lqa$TVD_WT))]
  } else {
    focus_year <- max(lqa$YEAR)
  }

  if (has_age) {
    if (!is.null(age_focus_year)) {
      age_focus_year <- as.integer(age_focus_year[[1L]])
      if (!age_focus_year %in% aqa$YEAR) {
        stop("`age_focus_year = ", age_focus_year, "` not found in `age_single`. Available years: ",
             paste(aqa$YEAR, collapse = ", "), call. = FALSE)
      }
    } else if (any(!is.na(aqa$BootESS_AGE) & aqa$BootESS_AGE > 0)) {
      age_focus_year <- aqa$YEAR[which.min(ifelse(is.na(aqa$BootESS_AGE), Inf, aqa$BootESS_AGE))]
    } else {
      age_focus_year <- max(aqa$YEAR)
    }
  }

  if (!is.null(save_path) && nzchar(save_path)) {
    dir_p <- dirname(save_path)
    if (!dir.exists(dir_p)) dir.create(dir_p, recursive = TRUE, showWarnings = FALSE)
    ext <- tolower(tools::file_ext(save_path))
    if (ext == "pdf") {
      grDevices::pdf(file = save_path, width = width, height = height)
    } else {
      grDevices::png(filename = save_path, width = width, height = height, units = "in", res = as.integer(dpi))
    }
    dev_opened <- grDevices::dev.cur()
    on.exit(grDevices::dev.off(dev_opened), add = TRUE)
  }

  oma_use <- if (!is.null(title) && nzchar(title)) c(0, 0, 2.3, 0) else c(0, 0, 0, 0)
  op <- graphics::par(mfrow = c(3L, 2L), mar = c(4.2, 4.5, 2.8, 1.2), oma = oma_use)
  on.exit(graphics::par(op), add = TRUE)

  ## ---------------------------------------------------------------------------
  ## Panel A: Focal Year Catch-Weighted vs. Raw Length Composition + 95% CI
  ## ---------------------------------------------------------------------------
  lf_sub <- lf1[YEAR == focus_year]
  has_raw_col <- "FREQ_RAW" %in% names(lf_sub) && any(!is.na(lf_sub$FREQ_RAW))
  if ("SEX" %in% names(lf_sub)) {
    lf_f <- lf_sub[, .(
      FREQ      = sum(FREQ, na.rm = TRUE),
      FREQ_RAW  = if (has_raw_col) sum(FREQ_RAW, na.rm = TRUE) else NA_real_,
      BOOT_MEAN = if (all(is.na(BOOT_MEAN))) NA_real_ else sum(BOOT_MEAN, na.rm = TRUE),
      BOOT_SD_C = if (all(is.na(BOOT_SD)))   NA_real_ else sqrt(sum(BOOT_SD^2, na.rm = TRUE))
    ), by = .(LENGTH)]
    lf_f[, `:=`(
      CI_LO = pmax(0.0, BOOT_MEAN - 1.96 * BOOT_SD_C),
      CI_HI = pmin(1.0, BOOT_MEAN + 1.96 * BOOT_SD_C)
    )]
  } else {
    lf_f <- data.table::copy(lf_sub)
    if (!has_raw_col) lf_f[, FREQ_RAW := NA_real_]
  }
  data.table::setorder(lf_f, LENGTH)

  act_bins <- which(lf_f$FREQ > 1e-4 | (!is.na(lf_f$FREQ_RAW) & lf_f$FREQ_RAW > 1e-4))
  if (length(act_bins) >= 2L) {
    i_min <- max(1L, min(act_bins) - 2L)
    i_max <- min(nrow(lf_f), max(act_bins) + 2L)
    lf_f  <- lf_f[i_min:i_max]
  }

  ymax_a <- max(c(lf_f$FREQ, lf_f$CI_HI, lf_f$FREQ_RAW), na.rm = TRUE)
  if (!is.finite(ymax_a) || ymax_a <= 0) ymax_a <- 0.1
  graphics::plot(
    NULL, xlim = range(lf_f$LENGTH), ylim = c(0, ymax_a * 1.20),
    xlab = "Length Bin (cm)", ylab = "Proportion",
    main = sprintf("A. %d Catch-Weighting Shift & 95%% CI", focus_year)
  )
  graphics::grid(col = "gray88")
  if (any(!is.na(lf_f$CI_LO) & !is.na(lf_f$CI_HI))) {
    graphics::polygon(
      c(lf_f$LENGTH, rev(lf_f$LENGTH)),
      c(lf_f$CI_LO, rev(lf_f$CI_HI)),
      col = grDevices::adjustcolor("#1b6ca8", alpha.f = 0.24), border = NA
    )
  }
  if (has_raw_col) {
    graphics::lines(lf_f$LENGTH, lf_f$FREQ_RAW, col = "#d95f02", lwd = 2.0, lty = 2)
  }
  graphics::lines(lf_f$LENGTH, lf_f$FREQ, col = "#1b365d", lwd = 2.4)
  lqa_f <- lqa[YEAR == focus_year]
  leg_a <- c(
    sprintf("Catch-Weighted FREQ%s", if (has_boot) " + 95% CI" else ""),
    if (has_raw_col && "TVD_WT" %in% names(lqa_f)) {
      sprintf("Raw Sample (TVD=%.2f, Shift=%+.1f cm)", lqa_f$TVD_WT[1L], lqa_f$MEAN_LEN_SHIFT[1L])
    } else NULL
  )
  graphics::legend(
    "topright", legend = leg_a,
    col = c("#1b365d", "#d95f02")[seq_along(leg_a)],
    lwd = c(2.4, 2.0)[seq_along(leg_a)], lty = c(1, 2)[seq_along(leg_a)],
    bty = "n", cex = 0.78
  )

  ## ---------------------------------------------------------------------------
  ## Panel B: Realized Cluster Design Effect (`DEFF_REALIZED = NSAMP / BootESS`)
  ## ---------------------------------------------------------------------------
  n_yr <- nrow(lqa)
  if (has_boot && any(!is.na(lqa$DEFF_REALIZED) & lqa$DEFF_REALIZED > 0)) {
    deff_vals <- pmax(0.5, lqa$DEFF_REALIZED)
    ymax_b    <- max(deff_vals, na.rm = TRUE) * 2.4
    bar_cols  <- ifelse(!is.na(lqa$DEFF_REALIZED) & lqa$DEFF_REALIZED > 40, "#c44e52", "#2b5c8f")
    if (n_yr <= 15L) {
      bp_b <- graphics::barplot(
        deff_vals, names.arg = lqa$YEAR, log = "y",
        ylim = c(0.8, max(35, ymax_b)), col = bar_cols, border = NA,
        xlab = "Year", ylab = "DEFF_REALIZED (log scale)",
        main = "B. Realized Cluster Design Effect (NSAMP / BootESS)"
      )
      graphics::grid(nx = NA, ny = NULL, col = "gray88")
      graphics::abline(h = c(5, 25), lty = 3, col = "gray45")
      graphics::text(bp_b, deff_vals, labels = sprintf("%.1f", lqa$DEFF_REALIZED), pos = 3, cex = 0.78)
    } else {
      graphics::plot(
        lqa$YEAR, deff_vals, type = "h", log = "y", lwd = 2.6, col = bar_cols,
        ylim = c(0.8, max(35, ymax_b)),
        xlab = "Year", ylab = "DEFF_REALIZED (log scale)",
        main = "B. Realized Cluster Design Effect (NSAMP / BootESS)"
      )
      graphics::grid(col = "gray88")
      graphics::abline(h = c(5, 25), lty = 3, col = "gray45")
      graphics::points(lqa$YEAR, deff_vals, pch = 16, cex = 0.85, col = bar_cols)
    }
    graphics::legend(
      "topright",
      legend = c("Normal (<= 40)", "High Clustering / Leverage (> 40)", "Typical Groundfish Band (5-25)"),
      col = c("#2b5c8f", "#c44e52", "gray45"), pch = c(15, 15, NA), lty = c(NA, NA, 3),
      bty = "n", cex = 0.74
    )
  } else {
    graphics::plot(
      lqa$YEAR, lqa$NHAUL, type = "b", pch = 16, lwd = 2.2, col = "#2b5c8f",
      ylim = c(0, max(lqa$NHAUL, na.rm = TRUE) * 1.2),
      xlab = "Year", ylab = "Sampled Hauls (NHAUL)",
      main = "B. Annual Sampled Hauls (boot_ess = FALSE)"
    )
    graphics::grid(col = "gray88")
  }

  ## ---------------------------------------------------------------------------
  ## Panel C: Cohort Bubble Plot (`AGE = TRUE`) or Coverage Audit (`AGE = FALSE`)
  ## ---------------------------------------------------------------------------
  if (has_age) {
    if ("SEX" %in% names(af1)) {
      af_bub <- af1[, .(
        FREQ       = sum(FREQ, na.rm = TRUE),
        ALK_METHOD = if ("ALK_METHOD" %in% names(af1)) ALK_METHOD[1L] else "annual"
      ), by = .(YEAR, AGE)]
    } else {
      af_bub <- data.table::copy(af1)
      if (!"ALK_METHOD" %in% names(af_bub)) af_bub[, ALK_METHOD := "annual"]
    }
    af_bub <- af_bub[FREQ > 0.005]
    meth_map <- c(
      annual = grDevices::adjustcolor("#1b365d", alpha.f = 0.72),
      ialk   = grDevices::adjustcolor("#15803d", alpha.f = 0.80),
      pool   = grDevices::adjustcolor("#d95f02", alpha.f = 0.78)
    )
    bg_vec <- meth_map[af_bub$ALK_METHOD]
    bg_vec[is.na(bg_vec)] <- meth_map[["annual"]]
    bub_scale <- if (nrow(aqa) > 20L) 4.6 else if (nrow(aqa) > 10L) 5.8 else 7.0

    yr_rng  <- range(aqa$YEAR)
    age_rng <- range(af1$AGE)
    graphics::plot(
      af_bub$YEAR, af_bub$AGE, type = "n",
      xlim = yr_rng + c(-0.45, 0.45), ylim = c(age_rng[1L] - 0.3, age_rng[2L] + 1.2),
      xaxt = if (nrow(aqa) <= 10L) "n" else "s",
      xlab = "Year", ylab = "Age (years)",
      main = "C. Cohort-Tracking Bubble Plot by ALK_METHOD"
    )
    if (nrow(aqa) <= 10L) graphics::axis(1L, at = sort(unique(aqa$YEAR)))
    graphics::grid(col = "gray88")
    graphics::points(
      af_bub$YEAR, af_bub$AGE,
      cex = sqrt(af_bub$FREQ) * bub_scale, pch = 21, bg = bg_vec, col = "#0f172a"
    )
    meths_pres <- intersect(c("annual", "ialk", "pool"), unique(af_bub$ALK_METHOD))
    meth_labs  <- c(
      annual = 'ALK_METHOD = "annual"',
      ialk   = 'ALK_METHOD = "ialk"',
      pool   = 'ALK_METHOD = "pool"'
    )[meths_pres]
    graphics::legend(
      "topleft", legend = meth_labs, pt.bg = meth_map[meths_pres],
      pch = 21, col = "#0f172a", pt.cex = 1.3, bty = "n", cex = 0.76
    )
  } else {
    cov_y  <- if ("COVERED_CATCH_PROP" %in% names(lqa)) lqa$COVERED_CATCH_PROP else rep(NA_real_, n_yr)
    gear_y <- if ("AVEWT_GEAR_PROP" %in% names(lqa))    lqa$AVEWT_GEAR_PROP    else rep(NA_real_, n_yr)
    graphics::plot(
      lqa$YEAR, cov_y, type = "b", pch = 16, lwd = 2.3, col = "#1b365d",
      ylim = c(0, 1.12), xlab = "Year", ylab = "Proportion of Catch",
      main = "C. Catch Coverage & Gear AVEWT Audit"
    )
    graphics::grid(col = "gray88")
    graphics::lines(lqa$YEAR, gear_y, type = "b", pch = 17, lwd = 2.0, lty = 2, col = "#15803d")
    graphics::abline(h = c(0.70, 0.80), lty = 3, col = c("#c44e52", "gray50"))
    graphics::legend(
      "bottomright",
      legend = c("COVERED_CATCH_PROP (>= 0.70)", "AVEWT_GEAR_PROP (>= 0.80)"),
      col = c("#1b365d", "#15803d"), pch = c(16, 17), lty = c(1, 2), lwd = 2.0, bty = "n", cex = 0.76
    )
  }

  ## ---------------------------------------------------------------------------
  ## Panel D: Length vs. Age `BootESS` (+/- 2 MC SE) & Bottleneck
  ## ---------------------------------------------------------------------------
  if (has_age && has_boot) {
    comb_ess <- merge(
      lqa[, .(YEAR, BootESS, BootESS_MC_CV)],
      aqa[, .(YEAR, BootESS_AGE, BootESS_AGE_MC_CV, BOTTLENECK)],
      by = "YEAR", all = TRUE
    )
    data.table::setorder(comb_ess, YEAR)
    l_se <- ifelse(is.na(comb_ess$BootESS_MC_CV), 0.0, comb_ess$BootESS * comb_ess$BootESS_MC_CV)
    a_se <- ifelse(is.na(comb_ess$BootESS_AGE_MC_CV), 0.0, comb_ess$BootESS_AGE * comb_ess$BootESS_AGE_MC_CV)
    ymax_d <- max(c(comb_ess$BootESS + 2 * l_se, comb_ess$BootESS_AGE + 2 * a_se), na.rm = TRUE) * 1.24
    if (!is.finite(ymax_d) || ymax_d <= 0) ymax_d <- 100

    dx <- if (nrow(comb_ess) <= 15L) 0.12 else 0.0
    graphics::plot(
      comb_ess$YEAR - dx, comb_ess$BootESS, pch = 16, cex = 1.15, col = "#2b5c8f",
      xlim = range(comb_ess$YEAR) + c(-0.5, 0.5), ylim = c(0, ymax_d),
      xaxt = if (nrow(comb_ess) <= 10L) "n" else "s",
      xlab = "Year", ylab = "Bootstrap Effective Sample Size",
      main = "D. Length vs. Age BootESS (+/- 2 MC SE)"
    )
    if (nrow(comb_ess) <= 10L) graphics::axis(1L, at = comb_ess$YEAR)
    graphics::grid(col = "gray88")
    if (nrow(comb_ess) > 10L) {
      graphics::lines(comb_ess$YEAR, comb_ess$BootESS, col = grDevices::adjustcolor("#2b5c8f", 0.5), lwd = 1.4)
      graphics::lines(comb_ess$YEAR, comb_ess$BootESS_AGE, col = grDevices::adjustcolor("#d95f02", 0.5), lwd = 1.4)
    }

    ok_l <- which(!is.na(comb_ess$BootESS) & l_se > 1e-6)
    if (length(ok_l) > 0L) {
      graphics::arrows(
        comb_ess$YEAR[ok_l] - dx, pmax(0, comb_ess$BootESS[ok_l] - 2 * l_se[ok_l]),
        comb_ess$YEAR[ok_l] - dx, comb_ess$BootESS[ok_l] + 2 * l_se[ok_l],
        angle = 90, code = 3, length = 0.035, col = "#2b5c8f", lwd = 1.7
      )
    }
    ok_a <- which(!is.na(comb_ess$BootESS_AGE))
    if (length(ok_a) > 0L) {
      is_oto <- !is.na(comb_ess$BOTTLENECK[ok_a]) & comb_ess$BOTTLENECK[ok_a] == "OTOLITH_SAMPLING"
      graphics::points(
        comb_ess$YEAR[ok_a] + dx, comb_ess$BootESS_AGE[ok_a],
        pch = ifelse(is_oto, 24, 17), bg = "#fee2e2",
        col = ifelse(is_oto, "#b91c1c", "#d95f02"), cex = 1.2, lwd = 1.6
      )
      ok_ase <- ok_a[a_se[ok_a] > 1e-6]
      if (length(ok_ase) > 0L) {
        graphics::arrows(
          comb_ess$YEAR[ok_ase] + dx, pmax(0, comb_ess$BootESS_AGE[ok_ase] - 2 * a_se[ok_ase]),
          comb_ess$YEAR[ok_ase] + dx, comb_ess$BootESS_AGE[ok_ase] + 2 * a_se[ok_ase],
          angle = 90, code = 3, length = 0.035, col = "#d95f02", lwd = 1.7
        )
      }
      if (nrow(comb_ess) <= 10L) {
        graphics::text(
          comb_ess$YEAR[ok_a] + dx, comb_ess$BootESS_AGE[ok_a] + 2 * a_se[ok_a],
          labels = comb_ess$BOTTLENECK[ok_a], pos = 3, cex = 0.64, col = "#7c2d12"
        )
      }
    }
    graphics::legend(
      "topright",
      legend = c("Length BootESS", "Age BootESS", "Otolith-Limited (< 0.50)"),
      col = c("#2b5c8f", "#d95f02", "#b91c1c"), pch = c(16, 17, 24), pt.bg = c(NA, NA, "#fee2e2"),
      bty = "n", cex = 0.75
    )
  } else if (has_boot) {
    l_se <- ifelse(is.na(lqa$BootESS_MC_CV), 0.0, lqa$BootESS * lqa$BootESS_MC_CV)
    ymax_d <- max(c(lqa$BootESS + 2 * l_se, lqa$BootESS_VR, lqa$NHAUL), na.rm = TRUE) * 1.20
    graphics::plot(
      lqa$YEAR, lqa$BootESS, type = "b", pch = 16, lwd = 2.2, col = "#2b5c8f",
      ylim = c(0, ymax_d), xlab = "Year", ylab = "Sample Size",
      main = "D. BootESS (+/- 2 MC SE) vs. BootESS_VR & NHAUL"
    )
    graphics::grid(col = "gray88")
    ok_l <- which(l_se > 1e-6)
    if (length(ok_l) > 0L) {
      graphics::arrows(
        lqa$YEAR[ok_l], pmax(0, lqa$BootESS[ok_l] - 2 * l_se[ok_l]),
        lqa$YEAR[ok_l], lqa$BootESS[ok_l] + 2 * l_se[ok_l],
        angle = 90, code = 3, length = 0.035, col = "#2b5c8f", lwd = 1.7
      )
    }
    graphics::lines(lqa$YEAR, lqa$BootESS_VR, type = "b", pch = 1, lty = 2, col = "#15803d", lwd = 1.8)
    graphics::lines(lqa$YEAR, lqa$NHAUL, type = "b", pch = 17, lty = 3, col = "#d97706", lwd = 1.8)
    graphics::legend(
      "topright", legend = c("BootESS (HM)", "BootESS_VR", "Sampled Hauls (NHAUL)"),
      col = c("#2b5c8f", "#15803d", "#d97706"), pch = c(16, 1, 17), lty = c(1, 2, 3),
      bty = "n", cex = 0.76
    )
  } else {
    graphics::plot(
      lqa$YEAR, lqa$NSAMP, type = "b", pch = 16, lwd = 2.2, col = "#1b365d",
      xlab = "Year", ylab = "Measured Fish (NSAMP)", main = "D. Annual Measured Lengths (NSAMP)"
    )
    graphics::grid(col = "gray88")
  }

  ## ---------------------------------------------------------------------------
  ## Panel E: Focal Year Age Comp + 95% CI (`AGE = TRUE`) or By-Gear Length Comps
  ## ---------------------------------------------------------------------------
  if (has_age) {
    af_sub <- af1[YEAR == age_focus_year]
    if ("SEX" %in% names(af_sub)) {
      af_f <- af_sub[, .(
        FREQ      = sum(FREQ, na.rm = TRUE),
        BOOT_MEAN = if (all(is.na(BOOT_MEAN))) NA_real_ else sum(BOOT_MEAN, na.rm = TRUE),
        BOOT_SD_C = if (all(is.na(BOOT_SD)))   NA_real_ else sqrt(sum(BOOT_SD^2, na.rm = TRUE))
      ), by = .(AGE)]
      af_f[, `:=`(
        CI_LO = pmax(0.0, BOOT_MEAN - 1.96 * BOOT_SD_C),
        CI_HI = pmin(1.0, BOOT_MEAN + 1.96 * BOOT_SD_C)
      )]
    } else {
      af_f <- data.table::copy(af_sub)
    }
    data.table::setorder(af_f, AGE)
    aqa_f <- aqa[YEAR == age_focus_year]
    ymax_e <- max(c(af_f$FREQ, af_f$CI_HI), na.rm = TRUE) * 1.22
    if (!is.finite(ymax_e) || ymax_e <= 0) ymax_e <- 0.2

    bp_e <- graphics::barplot(
      af_f$FREQ, names.arg = af_f$AGE,
      col = grDevices::adjustcolor("#2b5c8f", alpha.f = 0.78), border = NA,
      ylim = c(0, ymax_e), xlab = "Age (years)", ylab = "Age Proportion",
      main = sprintf(
        "E. %d Age Comp (%d Otoliths, %s%s)",
        age_focus_year, aqa_f$NSAMP_AGE[1L], aqa_f$ALK_METHOD[1L],
        if (!is.na(aqa_f$BootESS_AGE[1L])) sprintf(", ESS=%.0f", aqa_f$BootESS_AGE[1L]) else ""
      )
    )
    graphics::grid(nx = NA, ny = NULL, col = "gray88")
    nz_e <- which(!is.na(af_f$CI_HI) & !is.na(af_f$CI_LO) & (af_f$CI_HI > af_f$CI_LO + 1e-6))
    if (length(nz_e) > 0L) {
      graphics::arrows(
        bp_e[nz_e], af_f$CI_LO[nz_e], bp_e[nz_e], af_f$CI_HI[nz_e],
        angle = 90, code = 3, length = 0.038, col = "#0f172a", lwd = 1.7
      )
    }
    if (any(!is.na(af_f$BOOT_MEAN))) {
      graphics::points(bp_e, af_f$BOOT_MEAN, pch = 18, col = "#d95f02", cex = 1.15)
      graphics::legend(
        "topright", legend = c("Point Estimate FREQ", "Bootstrap Mean + 95% CI"),
        pch = c(15, 18), col = c(grDevices::adjustcolor("#2b5c8f", 0.78), "#d95f02"),
        bty = "n", cex = 0.76
      )
    }
  } else if (nrow(lf1.1) > 0L) {
    lfg_f <- lf1.1[YEAR == focus_year]
    if ("SEX" %in% names(lfg_f)) {
      lfg_f <- lfg_f[, .(FREQ = sum(FREQ, na.rm = TRUE), BootESS = BootESS[1L]), by = .(GEAR, LENGTH)]
    }
    gears_u <- sort(unique(lfg_f$GEAR))
    g_cols  <- c(TRW = "#1b365d", POT = "#d95f02", HAL = "#15803d")
    ymax_e  <- max(lfg_f$FREQ, na.rm = TRUE) * 1.20
    graphics::plot(
      NULL, xlim = range(lf_f$LENGTH), ylim = c(0, ymax_e),
      xlab = "Length Bin (cm)", ylab = "Gear Proportion",
      main = sprintf("E. %d By-Gear Length Compositions", focus_year)
    )
    graphics::grid(col = "gray88")
    leg_g <- character(length(gears_u))
    for (gi in seq_along(gears_u)) {
      gr <- gears_u[gi]
      sg <- lfg_f[GEAR == gr]
      data.table::setorder(sg, LENGTH)
      cc <- if (gr %in% names(g_cols)) g_cols[[gr]] else "#334155"
      graphics::lines(sg$LENGTH, sg$FREQ, lwd = 2.3, lty = gi, col = cc)
      leg_g[gi] <- sprintf("%s%s", gr, if (!is.na(sg$BootESS[1L])) sprintf(" (ESS=%.0f)", sg$BootESS[1L]) else "")
    }
    graphics::legend(
      "topright", legend = leg_g,
      col = ifelse(gears_u %in% names(g_cols), g_cols[gears_u], "#334155"),
      lwd = 2.3, lty = seq_along(gears_u), bty = "n", cex = 0.78
    )
  } else {
    graphics::plot.new()
    graphics::title(main = "E. No Gear/Age Slices Available")
  }

  ## ---------------------------------------------------------------------------
  ## Panel F: Catch-Weighted vs. Raw Mean Length Trajectory Across Years
  ## ---------------------------------------------------------------------------
  has_raw_mu <- "MEAN_LEN_RAW" %in% names(lqa) && any(!is.na(lqa$MEAN_LEN_RAW))
  yrng_f <- range(c(lqa$MEAN_LEN_WT, if (has_raw_mu) lqa$MEAN_LEN_RAW else NULL), na.rm = TRUE)
  pad_f  <- max(2.5, diff(yrng_f) * 0.22)
  graphics::plot(
    lqa$YEAR, lqa$MEAN_LEN_WT, type = if (n_yr > 1L) "b" else "p",
    pch = 16, lwd = 2.3, col = "#1b365d",
    ylim = c(yrng_f[1L] - pad_f * 0.6, yrng_f[2L] + pad_f),
    xaxt = if (n_yr <= 10L) "n" else "s",
    xlab = "Year", ylab = "Mean Fish Length (cm)",
    main = "F. Catch-Weighted vs. Raw Mean Length"
  )
  if (n_yr <= 10L) graphics::axis(1L, at = lqa$YEAR)
  graphics::grid(col = "gray88")
  if (has_raw_mu) {
    graphics::lines(
      lqa$YEAR, lqa$MEAN_LEN_RAW, type = if (n_yr > 1L) "b" else "p",
      pch = 1, lty = 2, lwd = 2.0, col = "#d95f02"
    )
  }
  graphics::points(
    focus_year, lqa[YEAR == focus_year]$MEAN_LEN_WT[1L],
    pch = 1, cex = 2.1, lwd = 2.0, col = "#c44e52"
  )
  graphics::legend(
    "topleft",
    legend = c(
      "Catch-Weighted (MEAN_LEN_WT)",
      if (has_raw_mu) "Raw Sample (MEAN_LEN_RAW)" else NULL,
      sprintf("Panel A Focus Year (%d)", focus_year)
    ),
    col = c("#1b365d", if (has_raw_mu) "#d95f02" else NULL, "#c44e52"),
    pch = c(16, if (has_raw_mu) 1 else NULL, 1),
    lty = c(1, if (has_raw_mu) 2 else NULL, NA),
    lwd = 2.0, bty = "n", cex = 0.76
  )

  if (!is.null(title) && nzchar(title)) {
    graphics::mtext(title, side = 3L, outer = TRUE, line = 0.5, cex = 1.15, font = 2L, col = "#1b365d")
  }

  invisible(qa)
}
