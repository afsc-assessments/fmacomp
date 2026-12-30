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

  boot_y  <- lapply(seq_len(n_years), function(i) matrix(0.0, nrow = n_cells, ncol = B))
  boot_yg <- lapply(seq_len(n_yg),    function(i) matrix(0.0, nrow = n_cells, ncol = B))
  boot_ay <- NULL
  boot_ayg <- NULL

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
        if (!is_ann && !need_pool_boot) next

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
        } else {
          prob_ys1 <- norm_alk_with_fallback(cnt_ys[[1L]], prob_y)
          prob_ys2 <- norm_alk_with_fallback(cnt_ys[[2L]], prob_y)
          boot_ay[[af_yi]][, b] <- project_forward_alk_vec(y_raw_mat[, yi_lf], max_raw_len, TRUE, prob_y, prob_ys1, prob_ys2)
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
              boot_ay[[af_yi]][, b] <- deconvolve_ialk_vec(
                y_raw_mat[, yi_lf], max_raw_len, use_sex, G_all_b, G_s_b,
                max_iter = ialk_max_iter, tol = ialk_tol
              )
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
              boot_ayg[[out_gi]][, b] <- deconvolve_ialk_vec(
                yg_raw_mat[, lf_gi], max_raw_len, use_sex, Gg_b, Ggs_b,
                max_iter = ialk_max_iter, tol = ialk_tol
              )
            }
          }
        }
      }
    }
  }

  list(boot_y, boot_yg, boot_ay, boot_ayg)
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
  has_age_boot <- isTRUE(AGE) && !is.null(ages) && nrow(ages) > 0L && !is.null(AF1) && nrow(AF1) > 0L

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

    af_years <- sort(unique(AF1$YEAR))
    annual_af_years <- if ("ALK_METHOD" %in% names(AF1)) {
      sort(unique(AF1[ALK_METHOD == "annual", YEAR]))
    } else {
      af_years
    }
    borrow_af_years <- setdiff(af_years, annual_af_years)

    af_yg_meta <- unique(AF1.1[, .(YEAR, GEAR)])
    data.table::setorder(af_yg_meta, YEAR, GEAR)
    af_yg_keys <- paste(af_yg_meta$YEAR, af_yg_meta$GEAR, sep = "_")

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
      as.integer(afg_bor_lf_gi)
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
  if (has_age_boot) {
    boot_ay  <- stats::setNames(res_boot[[3L]], as.character(af_years))
    boot_ayg <- stats::setNames(res_boot[[4L]], af_yg_keys)
  }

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
    ay_names     <- names(boot_ay)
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
  boot_ess = FALSE,
  boot_n = 500L,
  boot_seed = NULL,
  default_deff = 3.0
) {
  alk_borrow <- normalize_alk_borrow(alk_borrow)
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
    tvd_cmp <- merge(LF1[, .(YEAR, LENGTH, FREQ)], raw_bin_dt[, .(YEAR, LENGTH, P_RAW)],
                     by = c("YEAR", "LENGTH"), all.x = TRUE)
  } else {
    raw_bin_dt <- y_kept[, .(RAW_N = sum(SUM_FREQUENCY)), by = .(YEAR, SEX, LENGTH = LEN_BIN)]
    raw_bin_dt[, P_RAW := RAW_N / sum(RAW_N), by = .(YEAR)]
    tvd_cmp <- merge(LF1[, .(YEAR, SEX, LENGTH, FREQ)], raw_bin_dt[, .(YEAR, SEX, LENGTH, P_RAW)],
                     by = c("YEAR", "SEX", "LENGTH"), all.x = TRUE)
  }
  tvd_cmp[is.na(P_RAW), P_RAW := 0.0]
  tvd_dt <- tvd_cmp[, .(TVD_WT = 0.5 * sum(abs(FREQ - P_RAW))), by = .(YEAR)]

  catch_cov_summary <- merge(catch_cov_summary, avewt_tier_summary, by = "YEAR", all.x = TRUE)
  catch_cov_summary <- merge(catch_cov_summary, mean_len_dt, by = "YEAR", all.x = TRUE)
  catch_cov_summary <- merge(catch_cov_summary, tvd_dt, by = "YEAR", all.x = TRUE)
  data.table::setorder(catch_cov_summary, YEAR)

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
      if (nrow(ages) == 0L) {
        warning("AGE = TRUE requested, but no observer age records met min_age/gear filters.", call. = FALSE)
        AF1 <- data.table::data.table()
        AF1.1 <- data.table::data.table()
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
          ialk_tol            = ialk_tol
        )
        AF1   <- age_res$age_single
        AF1.1 <- age_res$age_by_gear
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
  alk_bin_fallback_cm = 5L,
  alk_borrow = "none",
  min_ages = 1L,
  max_raw_len = NULL,
  ialk_smooth_sd = 1.5,
  ialk_max_iter = 200L,
  ialk_tol = 1e-7
) {
  alk_borrow <- normalize_alk_borrow(alk_borrow)
  min_ages_num <- as.numeric(min_ages)
  if (is.na(min_ages_num) || min_ages_num < 1) min_ages_num <- 1

  age_vec <- seq.int(as.integer(min_age), as.integer(max_age))
  K_ages <- length(age_vec)
  sexs <- c("1", "2", "3")
  bw <- max(1L, as.integer(alk_bin_fallback_cm))
  if (is.null(max_raw_len)) {
    max_raw_len <- as.integer(ceiling(max(c(LF1$LENGTH, ages$LENGTH, 1))))
  }

  ages <- data.table::copy(ages)
  ages[, L_COARSE := floor(LENGTH / bw) * bw]

  all_lf_years <- sort(unique(LF1$YEAR))
  yr_age_totals <- ages[, .(N_TOT = .N), by = .(YEAR)]
  annual_years <- sort(intersect(all_lf_years, yr_age_totals[N_TOT >= min_ages_num, YEAR]))
  borrow_years <- if (alk_borrow == "none") integer(0) else sort(setdiff(all_lf_years, annual_years))

  if (length(annual_years) == 0L && length(borrow_years) == 0L) {
    return(list(age_single = data.table::data.table(), age_by_gear = data.table::data.table()))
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
  AF1_ann <- NULL
  AF11_ann <- NULL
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
  }

  ## ---------------------------------------------------------------------------
  ## Part 2: Borrowed Years (`"pool"` or `"ialk"` for `N_TOT < min_ages`)
  ## ---------------------------------------------------------------------------
  AF1_bor <- NULL
  AF11_bor <- NULL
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
    bor_s_rows <- lapply(borrow_years, function(yr_b) {
      sub_lf <- LF1[YEAR == yr_b & FREQ > 0]
      p_raw <- lf_slice_to_raw_vec(sub_lf, SEX)
      if (alk_borrow == "pool") {
        p_age <- project_forward_alk_vec(p_raw, max_raw_len, SEX, p_pool_all,
                                         if (SEX) p_pool_s1 else NULL, if (SEX) p_pool_s2 else NULL)
        cov_val <- if (!SEX) sum(p_raw[exact_1cm_pos]) else NA_real_
      } else {
        p_age <- deconvolve_ialk_vec(p_raw, max_raw_len, SEX, G_all_pt, G_s_pt,
                                     max_iter = ialk_max_iter, tol = ialk_tol)
        cov_val <- NA_real_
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

    # B2. Multi-Gear Borrowed Years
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

  list(age_single = AF1, age_by_gear = AF1.1)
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
  boot_ess          = TRUE,
  boot_n            = 500L,
  boot_seed         = NULL,
  default_deff      = 3.0,
  afsc_con          = NULL,
  akfin_con         = NULL,
  sql_dir           = NULL,
  raw_data          = NULL
) {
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

  structure(
    list(
      length_qa      = length_qa,
      gear_length_qa = gear_length_qa,
      age_qa         = age_qa
    ),
    class = c("fma_diagnostics", "list")
  )
}
