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
  ".", "..keep_cc", ".FT_ACTUAL_DATE", ".FT_DATE", ".FT_ID", ".LD_DATE", ".LD_ROW_ID",
  ".d1", ".d2", ".d3", ".dc1", ".dc2", ".dc3", ".dc4",
  ".wt_y", ".wt_yagm", ".wt_yam", ".wt_yaq", ".wt_yg", ".wt_ygm", ".wt_ygq",
  "AFG_POS", "AFY_POS", "AGE", "AGE_0", "AGE_BIN", "AGE_ESS_RATIO", "AGE_INT",
  "AGE_TO_LEN_ESS", "AG_GRP", "AG_IDX", "AH_IDX", "ALK_EXACT_COV", "ALK_METHOD",
  "AREA", "AREA2", "AVEWT", "AVEWT_EXACT_PROP", "AVEWT_GEAR_PROP", "AVEWT_TIER",
  "AVE_WT", "AV_IDX", "BIN_0", "BIN_IDX", "BOOT_MEAN", "BOOT_MEAN_AGE",
  "BOOT_POS_PROP", "BOOT_SD", "BOOT_SD_C", "BOTTLENECK",
  "BootESS", "BootESS_AGE", "BootESS_AGE_MC_CV", "BootESS_AGE_VR",
  "BootESS_LEN", "BootESS_MC_CV", "BootESS_NEW", "BootESS_VR",
  "CAAL_ESS_RATIO", "CATCH_AGE_PROP", "CATCH_PROP_IN_H1", "CATCH_PROP_IN_V1",
  "CELL", "CELL_ID", "CI_HI", "CI_LO", "CNT", "COVERED", "COVERED_CATCH_PROP",
  "CRUISE", "DEFF", "DEFF_AGE_REALIZED", "DEFF_B", "DEFF_BORROW", "DEFF_CAAL",
  "DEFF_CAAL_BORROW", "DEFF_REALIZED", "DEFF_S", "DELIVERING_VESSEL",
  "DELIVERY_DATE", "ESS_PER_HAUL", "ESS_RATIO", "EXACT_ALK",
  "EXTRAPOLATED_WEIGHT", "F", "FISH_TICKET_NO", "FREQ", "FREQ_RAW", "GEAR", "GEAR_0",
  "GEAR_ID", "HAUL_JOIN", "HAUL_UID", "HDAY", "H_COUNT", "H_DISP", "H_IDX",
  "H_START", "JOINT_WT", "LANDING_REPORT_ID", "LENGTH", "LEN_BIN", "LEN_INT",
  "LF_GI", "L_COARSE", "MAX_ABS_BIAS", "MEAN_AGE", "MEAN_BootESS_BIN",
  "MEAN_LEN_AT_AGE", "MEAN_LEN_BIN", "MEAN_LEN_RAW", "MEAN_LEN_SHIFT",
  "MEAN_LEN_WT", "MEAN_MC_CV", "MEAN_POS_PROP", "MEDIAN_BootESS_CLAA",
  "MIN_BootESS_CLAA", "MONTH", "MONTH_WED", "NHAUL", "NHAUL_AGE", "NHAUL_BIN",
  "NSAMP", "NSAMP_AGE", "NSAMP_AGE_CLASS", "NSAMP_BIN", "NSAMP_CAAL",
  "NSAMP_CLAA", "NSTRATA", "NUMB", "NUMBER", "NVESSEL", "NVESSEL_AGE",
  "NVESSEL_BIN", "N_AGE", "N_AGES", "N_BIN", "N_FISH_S", "N_LBINS", "N_TOT",
  "N_VA", "OUT_IDX", "PERMIT", "POOL_NSAMP", "PRB", "PROP_V1_BINS", "P_AGE",
  "P_RAW", "QA_FLAG", "QUARTER", "Q_BIN", "Q_HAUL", "Q_STR", "Q_VES",
  "RAW_CELL_ID", "RAW_LEN_INT", "RAW_N", "SD_LEN_AT_AGE", "SEX", "SEX_0",
  "SEX_IDX", "SEX_INT", "SLICE_ID", "SL_BIAS", "SOURCE", "SPECIES", "STRATA",
  "STRATUM_KEY", "STR_SNUM", "SUM_FREQUENCY", "SUM_Q_1MQ", "SUM_W2_DIFF2",
  "SY_IDX", "SY_POS", "S_IDX", "TONS", "TONS_LANDED", "TOTAL_BootESS_CAAL",
  "TOTAL_BootESS_VR", "TOTAL_CATCH_TONS", "TVD_WT",
  "VESSEL", "VESSEL_UID", "VES_AKR_ADFG", "VES_CELL_NUM", "VES_SNUM",
  "V_BETWEEN", "V_CNT", "V_COUNT", "V_IDX", "V_SRS", "V_START", "V_WITHIN",
  "WEIGHT", "WEIGHT1", "WEIGHT2", "WEIGHT3", "WEIGHT4", "WEIGHTX",
  "WEIGHTX_GEAR", "WEIGHT_AGE", "WEIGHT_GEAR", "WT_B", "W_HAUL_S", "W_VES",
  "YAGMH_SFREQ", "YAGMH_SNUM", "YAGMH_STONS", "YAGM_NHAUL", "YAGM_NVESSEL",
  "YAGM_SFREQ", "YAGM_SNUM", "YAGM_STONS", "YAGM_TNUM", "YAGM_TONS",
  "YAG_TNUM", "YAG_TONS", "YEAR", "YG_IDX", "YG_TNUM", "YG_TONS", "Y_TNUM",
  "Y_TONS", "date_diff", "i.AVE_WT", "i.BOOT_MEAN", "i.BOOT_SD",
  "i.BootESS_AGE", "i.BootESS_AGE_VR", "i.BootESS_MC_CV", "i.BootESS_NEW",
  "i.BootESS_VR", "i.CI_HI", "i.CI_LO", "i.DEFF", "i.P_RAW", "i.TONS_LANDED"
))
