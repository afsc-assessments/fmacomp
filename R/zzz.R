# =============================================================================
# Package: fmacomp
# File: R/zzz.R
# Author: Steve Barbeaux (NOAA Fisheries, Alaska Fisheries Science Center)
# License: CC0-1.0 (U.S. Government Public Domain)
#
# Disclaimer: This repository is a scientific product and is not official
# communication of the National Oceanic and Atmospheric Administration, or the
# United States Department of Commerce. All NOAA GitHub project code is provided
# on an "as is" basis and the user assumes responsibility for its use.
# =============================================================================

#' fmacomp: Catch-Weighted Fishery Length and Age Compositions with Bootstrap ISS
#'
#' Constructs catch-representative North Pacific fishery length compositions,
#' hierarchical Age-Length Key (ALK) marginal age compositions, and 3-stage
#' hierarchical bootstrap Input Sample Sizes (`BootESS`) from NOAA/AFSC FMA
#' observer and AKFIN Catch Accounting databases, with OS keyring credential
#' helpers and Magnuson-Stevens Act Rule-of-Three confidentiality screening.
#'
#' @author Steve Barbeaux \email{steve.barbeaux@@noaa.gov}
#' @seealso [FMA_ISS()], [compute_catch_compositions()],
#'   [fma_connect_afsc()], [fma_connect_akfin()], [fma_screen_summary()]
#' @keywords internal
"_PACKAGE"

#' @useDynLib fmacomp, .registration = TRUE
#' @import data.table
NULL

.datatable.aware <- TRUE

# Suppress R CMD check NOTES for data.table non-standard evaluation (NSE) columns
utils::globalVariables(c(
  ".", ".FT_ACTUAL_DATE", ".FT_DATE", ".FT_ID", ".LD_DATE", ".LD_ROW_ID",
  ".d1", ".d2", ".d3", ".wt_y", ".wt_yagm", ".wt_yam", ".wt_yaq",
  ".wt_yg", ".wt_ygm", ".wt_ygq",
  "AGE", "AGE_BIN", "AGE_INT", "AG_GRP", "AG_IDX", "AH_IDX", "ALK_EXACT_COV",
  "ALK_METHOD", "AREA", "AREA2", "AVEWT", "AVE_WT", "AV_IDX", "BIN_IDX",
  "BootESS", "BootESS_AGE", "BootESS_AGE_VR", "BootESS_NEW", "BootESS_VR",
  "CELL", "CELL_ID", "CNT", "COVERED", "COVERED_CATCH_PROP", "CRUISE",
  "DEFF", "DEFF_BORROW", "DEFF_S", "DELIVERING_VESSEL", "DELIVERY_DATE",
  "EXACT_ALK", "EXTRAPOLATED_WEIGHT", "F", "FISH_TICKET_NO", "FREQ", "GEAR",
  "GEAR_ID", "HAUL_JOIN", "HAUL_UID", "HDAY", "H_COUNT", "H_DISP", "H_IDX",
  "H_START", "LANDING_REPORT_ID", "LENGTH", "LEN_BIN", "LEN_INT", "LF_GI",
  "L_COARSE", "MONTH", "MONTH_WED", "NHAUL", "NHAUL_AGE", "NSAMP", "NSAMP_AGE",
  "NSTRATA", "NUMB", "NUMBER", "NVESSEL", "NVESSEL_AGE", "N_AGE", "N_FISH_S",
  "N_TOT", "OUT_IDX", "PERMIT", "PRB", "P_AGE", "QUARTER", "Q_HAUL", "Q_STR",
  "Q_VES", "RAW_CELL_ID", "RAW_LEN_INT", "SEX", "SEX_IDX", "SEX_INT", "SOURCE",
  "SPECIES", "STRATA", "STRATUM_KEY", "STR_SNUM", "SUM_FREQUENCY",
  "SUM_Q_1MQ", "SUM_W2_DIFF2", "SY_IDX", "SY_POS", "S_IDX", "TONS", "TONS_LANDED",
  "VESSEL", "VESSEL_UID", "VES_AKR_ADFG", "VES_CELL_NUM", "VES_SNUM",
  "V_BETWEEN", "V_COUNT", "V_IDX", "V_SRS", "V_START", "V_WITHIN", "WEIGHT", "WEIGHT1", "WEIGHT2", "WEIGHT3",
  "WEIGHT4", "WEIGHTX", "WEIGHTX_GEAR", "WEIGHT_AGE", "WEIGHT_GEAR",
  "W_HAUL_S", "W_VES", "YAGMH_SFREQ", "YAGMH_SNUM", "YAGMH_STONS",
  "YAGM_NHAUL", "YAGM_NVESSEL", "YAGM_SFREQ", "YAGM_SNUM", "YAGM_STONS",
  "YAGM_TNUM", "YAGM_TONS", "YAG_TNUM", "YAG_TONS", "YEAR", "YG_IDX",
  "YG_TNUM", "YG_TONS", "Y_TNUM", "Y_TONS", "date_diff",
  "i.AVE_WT", "i.BootESS_AGE", "i.BootESS_AGE_VR", "i.BootESS_NEW",
  "i.BootESS_VR", "i.DEFF", "i.TONS_LANDED"
))
