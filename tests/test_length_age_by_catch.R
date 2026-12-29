# =============================================================================
# tests/test_length_age_by_catch.R
# =============================================================================
# Mathematical & regression verification for R/FMA_ISS.R (FMA_ISS)
# Uses 100% synthetic data (zero database access).
# =============================================================================

if (!requireNamespace("data.table", quietly = TRUE)) {
  stop("data.table is required to run test_length_age_by_catch.R", call. = FALSE)
}

library(data.table)
if (requireNamespace("fmacomp", quietly = TRUE)) {
  library(fmacomp)
} else {
  for (f in list.files("R", pattern = "\\.[Rr]$", full.names = TRUE)) source(f)
}

assert_near <- function(actual, expected, tol = 1e-12, label = "") {
  if (any(is.na(actual)) || max(abs(actual - expected)) > tol) {
    stop(sprintf(
      "Assertion failed [%s]: actual = %s vs expected = %s",
      label, paste(round(actual, 6), collapse = ","), paste(round(expected, 6), collapse = ",")
    ), call. = FALSE)
  }
}

## -----------------------------------------------------------------------------
## Test 1: Unbiased Multi-Stratum Catch Weighting + Within-Stratum Haul Weighting
##         + Missing Gear-Year Isolation + ALK Catch-at-Age (Unsexed & Sexed)
## -----------------------------------------------------------------------------
# Construct synthetic observer lengths:
# - Year 2023: ONLY TRW (2 months in Area 510 -> NSTRATA = 2), no POT at all!
#   Haul 1 (Month 1): NUMB = 9000, all 55 cm (freq = 40)
#   Haul 2 (Month 1): NUMB = 1000, all 45 cm (freq = 40) -> Month 1 true comp: 90% 55cm, 10% 45cm
#   Haul 3 (Month 2): NUMB = 5000, all 55 cm (freq = 40)
#   Blend catch 2023: Month 1 = 500 t, Month 2 = 500 t (equal AVEWT = 2 kg -> equal numbers!)
#   -> Year 2023 true catch comp: 0.5 * (0.10 at 45cm, 0.90 at 55cm) + 0.5 * (1.00 at 55cm)
#      = 0.05 at 45 cm, 0.95 at 55 cm!
#
# - Year 2024: Equal catch numbers in TRW (50%) and POT (50%), AVEWT = 2.0 kg everywhere:
#   * TRW (Month 1, Area 510): 10 length bins (41..50 cm), SUM_FREQUENCY = 4 each (total 40 > 30)
#   * POT (Month 2, Area 520):  2 length bins (60..61 cm), SUM_FREQUENCY = 20 each (total 40 > 30)
#   -> Legacy bug (summing YAGMH_SNUM over length rows) divides TRW by 10 bins and POT by 2 bins,
#      giving POT 83.33% of annual catch instead of 50.00%!
#   -> Refactored function must recover EXACT 50.00% in 41..50 cm (0.05 each) and
#      EXACT 50.00% in 60..61 cm (0.25 each)!

obs_rows <- rbindlist(list(
  # 2023 Haul 1 (Month 1, TRW): NUMB = 9000, 18000 kg (2 kg/fish), 55 cm
  data.table(SPECIES = 202, YEAR = 2023L, GEAR = "TRW", AREA2 = 510, AREA = 517,
             MONTH = 1L, QUARTER = 1L, CRUISE = 101L, VES_AKR_ADFG = 1001,
             HAUL_JOIN = "H1", SEX = "1", LENGTH = 55, SUM_FREQUENCY = 40,
             EXTRAPOLATED_WEIGHT = 18000, NUMB = 9000, SOURCE = "DOMESTIC"),
  # 2023 Haul 2 (Month 1, TRW): NUMB = 1000, 2000 kg (2 kg/fish), 45 cm
  data.table(SPECIES = 202, YEAR = 2023L, GEAR = "TRW", AREA2 = 510, AREA = 517,
             MONTH = 1L, QUARTER = 1L, CRUISE = 101L, VES_AKR_ADFG = 1002,
             HAUL_JOIN = "H2", SEX = "2", LENGTH = 45, SUM_FREQUENCY = 40,
             EXTRAPOLATED_WEIGHT = 2000, NUMB = 1000, SOURCE = "DOMESTIC"),
  # 2023 Haul 3 (Month 2, TRW): NUMB = 5000, 10000 kg (2 kg/fish), 55 cm
  data.table(SPECIES = 202, YEAR = 2023L, GEAR = "TRW", AREA2 = 510, AREA = 517,
             MONTH = 2L, QUARTER = 1L, CRUISE = 102L, VES_AKR_ADFG = 1001,
             HAUL_JOIN = "H3", SEX = "1", LENGTH = 55, SUM_FREQUENCY = 40,
             EXTRAPOLATED_WEIGHT = 10000, NUMB = 5000, SOURCE = "DOMESTIC"),
  # 2024 TRW Haul (Month 1, Area 510): 10 length bins (41..50 cm), 4 fish each = 40 fish
  data.table(SPECIES = 202, YEAR = 2024L, GEAR = "TRW", AREA2 = 510, AREA = 517,
             MONTH = 1L, QUARTER = 1L, CRUISE = 201L, VES_AKR_ADFG = 2001,
             HAUL_JOIN = "H4", SEX = rep(c("1", "2"), 5), LENGTH = 41:50, SUM_FREQUENCY = 4,
             EXTRAPOLATED_WEIGHT = 10000, NUMB = 5000, SOURCE = "DOMESTIC"),
  # 2024 POT Haul (Month 2, Area 520): 2 length bins (60..61 cm), 20 fish each = 40 fish
  data.table(SPECIES = 202, YEAR = 2024L, GEAR = "POT", AREA2 = 520, AREA = 521,
             MONTH = 2L, QUARTER = 1L, CRUISE = 202L, VES_AKR_ADFG = 2002,
             HAUL_JOIN = "H5", SEX = c("1", "2"), LENGTH = 60:61, SUM_FREQUENCY = 20,
             EXTRAPOLATED_WEIGHT = 10000, NUMB = 5000, SOURCE = "DOMESTIC")
))

catch_rows <- rbindlist(list(
  data.table(SPECIES = "PCOD", TONS = 500, MONTH_WED = "01", GEAR = "TRW", YEAR = 2023L, AREA = 517, SOURCE = "DOMESTIC"),
  data.table(SPECIES = "PCOD", TONS = 500, MONTH_WED = "02", GEAR = "TRW", YEAR = 2023L, AREA = 517, SOURCE = "DOMESTIC"),
  data.table(SPECIES = "PCOD", TONS = 1000, MONTH_WED = "01", GEAR = "TRW", YEAR = 2024L, AREA = 517, SOURCE = "DOMESTIC"),
  data.table(SPECIES = "PCOD", TONS = 1000, MONTH_WED = "02", GEAR = "POT", YEAR = 2024L, AREA = 521, SOURCE = "DOMESTIC")
))

# Synthetic age specimens in 2024 (deliberately oversampling 41..50 cm by 10x to verify
# ALK invariance under length-stratified otolith collection!):
# - Lengths 41..50 cm: 20 fish per cm bin, all Age 4 (200 otoliths)
# - Lengths 60..61 cm: 5 fish per cm bin -> 4 at Age 7 and 1 at Age 25 (capped at max_age = 20)
age_rows <- rbindlist(list(
  data.table(YEAR = 2024L, MONTH = "01", SPECIES = 202, GEAR = "TRW", NMFS_AREA = 517,
             HAUL_JOIN = "H4", SEX = rep(c("F", "M"), 100),
             LENGTH = rep(41:50, each = 20), AGE = 4L, SOURCE = "DOMESTIC"),
  data.table(YEAR = 2024L, MONTH = "02", SPECIES = 202, GEAR = "POT", NMFS_AREA = 521,
             HAUL_JOIN = "H5", SEX = c(rep("F", 5), rep("M", 5)),
             LENGTH = rep(60:61, each = 5), AGE = rep(c(7L, 7L, 7L, 7L, 25L), 2), SOURCE = "DOMESTIC")
))

avwt <- build_avewt_hierarchy(obs_rows)
assert_near(avwt$Y$AVE_WT, c(2.0, 2.0), label = "Haul-deduplicated AVEWT = 2.0 kg")

## --- Run Unsexed + Age (default len_bins = NULL -> 1:max_len) ---
res_unsex <- compute_catch_compositions(
  all_length_dt = obs_rows,
  catch_dt      = catch_rows,
  avwt_tables   = avwt,
  species       = 202,
  SEX           = FALSE,
  min_lengths   = 30L,
  len_bins      = NULL,
  AGE           = TRUE,
  age_dt        = age_rows,
  min_age       = 0L,
  max_age       = 20L,
  alk_by_gear   = TRUE
)

lf1 <- res_unsex$length_single
lf2 <- res_unsex$length_by_gear
af1 <- res_unsex$age_single
af2 <- res_unsex$age_by_gear

# Check 2023 within-stratum haul weighting + 2-month blend weighting
assert_near(lf1[YEAR == 2023 & LENGTH == 45, FREQ], 0.05, label = "2023 L=45 FREQ")
assert_near(lf1[YEAR == 2023 & LENGTH == 55, FREQ], 0.95, label = "2023 L=55 FREQ")
assert_near(sum(lf1[YEAR == 2023, FREQ]), 1.0, label = "2023 total FREQ = 1")

# Check 2024 unbiased 50/50 multi-stratum weighting despite 10 bins vs 2 bins!
assert_near(sum(lf1[YEAR == 2024 & LENGTH %in% 41:50, FREQ]), 0.50, label = "2024 TRW 41..50 share = 0.50")
assert_near(sum(lf1[YEAR == 2024 & LENGTH %in% 60:61, FREQ]), 0.50, label = "2024 POT 60..61 share = 0.50")
assert_near(sum(lf1[YEAR == 2024, FREQ]), 1.0, label = "2024 total FREQ = 1")

# Check no phantom 2023 POT rows in multi-gear output
stopifnot(nrow(lf2[YEAR == 2023 & GEAR == "POT"]) == 0L)
assert_near(sum(lf2[YEAR == 2024 & GEAR == "TRW", FREQ]), 1.0, label = "2024 TRW gear FREQ = 1")
assert_near(sum(lf2[YEAR == 2024 & GEAR == "POT", FREQ]), 1.0, label = "2024 POT gear FREQ = 1")

# Check 2024 catch-weighted Age Composition (Age 4 = 0.50, Age 7 = 0.40, Age 20+ = 0.10)
assert_near(af1[YEAR == 2024 & AGE == 4,  FREQ], 0.50, label = "2024 Age 4 = 0.50")
assert_near(af1[YEAR == 2024 & AGE == 7,  FREQ], 0.40, label = "2024 Age 7 = 0.40")
assert_near(af1[YEAR == 2024 & AGE == 20, FREQ], 0.10, label = "2024 Age 20+ = 0.10")
assert_near(sum(af1[YEAR == 2024, FREQ]), 1.0, label = "2024 Age total = 1.0")
assert_near(af2[YEAR == 2024 & GEAR == "TRW" & AGE == 4, FREQ], 1.0, label = "2024 TRW Age 4 = 1.0")
assert_near(af2[YEAR == 2024 & GEAR == "POT" & AGE == 7, FREQ], 0.80, label = "2024 POT Age 7 = 0.80")
assert_near(af2[YEAR == 2024 & GEAR == "POT" & AGE == 20, FREQ], 0.20, label = "2024 POT Age 20+ = 0.20")

## --- Run Sexed + Age ---
res_sex <- compute_catch_compositions(
  all_length_dt = obs_rows,
  catch_dt      = catch_rows,
  avwt_tables   = avwt,
  species       = 202,
  SEX           = TRUE,
  min_lengths   = 30L,
  len_bins      = NULL,
  AGE           = TRUE,
  age_dt        = age_rows,
  min_age       = 0L,
  max_age       = 20L,
  alk_by_gear   = TRUE
)
assert_near(sum(res_sex$length_single[YEAR == 2023, FREQ]), 1.0, label = "Sexed 2023 LF sum = 1")
assert_near(sum(res_sex$length_single[YEAR == 2024, FREQ]), 1.0, label = "Sexed 2024 LF sum = 1")
# Verify NSTRATA in 2023 Sex 1 is 2 (Month 1 & Month 2), proving MONTH is preserved in STRATA!
stopifnot(unique(res_sex$length_single[YEAR == 2023 & SEX == "1", NSTRATA]) == 2L)
assert_near(sum(res_sex$age_single[YEAR == 2024, FREQ]), 1.0, label = "Sexed 2024 AF sum = 1")

## -----------------------------------------------------------------------------
## Test 2: Rolling Nearest-Date Join (fuzzy_dates_dt)
## -----------------------------------------------------------------------------
ld_test <- data.table(
  DELIVERING_VESSEL = c(501, 501, 502),
  DELIVERY_DATE     = c("2009-03-10", "2009-06-01", "2009-04-15"),
  LENGTH            = c(50, 60, 70)
)
ft_test <- data.table(
  DELIVERING_VESSEL = c(501, 501, 502),
  DELIVERY_DATE     = c("2009-03-08", "2009-03-14", "2009-05-01"),
  TONS_LANDED       = c(25.5, 40.0, 99.0)
)
fz <- fuzzy_dates_dt(ld_test, ft_test, ndays = 7L)
# 2009-03-10 is 2 days from 03-08 (25.5 t) vs 4 days from 03-14 -> must pick 25.5 t!
assert_near(fz$TONS_LANDED[1], 25.5, label = "fuzzy_dates_dt closest match within 7d")
# 2009-06-01 (> 7d) and vessel 502 (16d away) must be NA!
stopifnot(is.na(fz$TONS_LANDED[2]), is.na(fz$TONS_LANDED[3]))

## -----------------------------------------------------------------------------
## Test 3: Configurable `min_lengths` and `len_bins` (matching BIN_LEN_DATA.r)
## -----------------------------------------------------------------------------
legacy_bin_fn <- if (file.exists("inst/scripts/legacy/BIN_LEN_DATA.r")) {
  "inst/scripts/legacy/BIN_LEN_DATA.r"
} else {
  system.file("scripts", "legacy", "BIN_LEN_DATA.r", package = "fmacomp")
}
if (nzchar(legacy_bin_fn) && file.exists(legacy_bin_fn)) {
  source(legacy_bin_fn)
  for (test_bins in list(seq(0.5, 119.5, 1), seq(4, 109, 3))) {
    dummy <- data.table(LENGTH = 1:125)
    legacy_binned <- BIN_LEN_DATA(dummy, len_bins = test_bins)
    setorder(legacy_binned, LENGTH)
    fast_binned <- map_to_len_bins(1:125, test_bins)
    assert_near(fast_binned, legacy_binned$BIN, label = "map_to_len_bins == BIN_LEN_DATA")
  }
}

# Verify passing coarse len_bins = seq(40, 60, 10) bins LF directly while preserving exact ALK ages!
res_binned <- compute_catch_compositions(
  all_length_dt = obs_rows,
  catch_dt      = catch_rows,
  avwt_tables   = avwt,
  species       = 202,
  SEX           = FALSE,
  min_lengths   = 40L,               # 2024 hauls each have 40 lengths; 2023 Month 1 has 80, Month 2 has 40
  len_bins      = c(40, 50, 60),
  AGE           = TRUE,
  age_dt        = age_rows,
  min_age       = 0L,
  max_age       = 20L
)
# In 2024: lengths 41..49 (9 bins * 0.05 = 0.45) map to bin 40; length 50 (0.05) maps to bin 50;
# lengths 60..61 (0.50) map to plus-bin 60!
assert_near(res_binned$length_single[YEAR == 2024 & LENGTH == 40, FREQ], 0.45, label = "Binned L=40")
assert_near(res_binned$length_single[YEAR == 2024 & LENGTH == 50, FREQ], 0.05, label = "Binned L=50")
assert_near(res_binned$length_single[YEAR == 2024 & LENGTH == 60, FREQ], 0.50, label = "Binned L=60+")
# And ALK age comp still uses raw 1-cm resolution (Age 4 = 0.50, Age 7 = 0.40, Age 20+ = 0.10)!
assert_near(res_binned$age_single[YEAR == 2024 & AGE == 4, FREQ], 0.50, label = "Coarse len_bins preserves 1-cm ALK")

# Verify raising min_lengths = 50L drops the 40-fish 2024 strata and 2023 Month 2, leaving ONLY 2023 Month 1
res_strict <- compute_catch_compositions(
  all_length_dt = obs_rows,
  catch_dt      = catch_rows,
  avwt_tables   = avwt,
  species       = 202,
  SEX           = FALSE,
  min_lengths   = 50L,
  len_bins      = seq(0.5, 69.5, 1)
)
stopifnot(identical(unique(res_strict[[1]]$YEAR), 2023L))
assert_near(res_strict[[1]][YEAR == 2023 & LENGTH == 44.5, FREQ], 0.10, label = "min_lengths=50 keeps only Month 1 (45cm -> bin 44.5)")
assert_near(res_strict[[1]][YEAR == 2023 & LENGTH == 54.5, FREQ], 0.90, label = "min_lengths=50 keeps only Month 1 (55cm -> bin 54.5)")

## -----------------------------------------------------------------------------
## Test 4: 3-Stage Bootstrap (`Vessel -> Haul -> Fish/Otolith`) & Option A Borrowing
## -----------------------------------------------------------------------------
# Build two contrasting years (each with 6 vessels x 2 hauls x 50 fish = 600 fish in Area 510):
#   - Year 2021 (Homogeneous vessels, rho = 0): every haul has identical 50/50 split at 45 & 60 cm
#     -> DEFF ~ 1.0, BootESS ~ 600 (near SRS fish count!)
#   - Year 2022 (Clustered vessels, strong rho > 0):
#       * Area 510 (Month 1, TRW, 50% catch): 3 vessels catch 95% 45cm / 5% 60cm;
#         3 vessels catch 5% 45cm / 95% 60cm -> strong vessel-level overdispersion (DEFF >> 5)!
#       * Area 520 (Month 2, TRW, 50% catch): SINGLE HAUL (H=1, V=1, 60 fish: 30 at 75cm, 30 at 76cm)
#         -> Must keep exact 50% catch at 75..76cm AND borrow high DEFF from (2022, TRW, Q1)!

mk_clustered_data <- function() {
  rows <- list()
  # 2021: 6 homogeneous vessels x 2 hauls = 12 hauls, 50 fish/haul (25 @ 45cm, 25 @ 60cm)
  h_id <- 1L
  for (v in 1:6) {
    for (h in 1:2) {
      rows[[length(rows) + 1L]] <- data.table(
        SPECIES = 202, YEAR = 2021L, GEAR = "TRW", AREA2 = 510, AREA = 517,
        MONTH = 1L, QUARTER = 1L, CRUISE = 300L + v, VES_AKR_ADFG = 3000 + v,
        VESSEL_UID = paste0("DOM_V_", 3000 + v),
        HAUL_JOIN = paste0("HB", h_id), SEX = c("1", "2"), LENGTH = c(45, 60),
        SUM_FREQUENCY = c(25, 25), EXTRAPOLATED_WEIGHT = 2000, NUMB = 1000, SOURCE = "DOMESTIC"
      )
      h_id <- h_id + 1L
    }
  }
  # 2022 Area 510: 6 strongly clustered vessels x 2 hauls = 12 hauls, 50 fish/haul
  for (v in 1:6) {
    f_pair <- if (v <= 3) c(48, 2) else c(2, 48)
    for (h in 1:2) {
      rows[[length(rows) + 1L]] <- data.table(
        SPECIES = 202, YEAR = 2022L, GEAR = "TRW", AREA2 = 510, AREA = 517,
        MONTH = 1L, QUARTER = 1L, CRUISE = 400L + v, VES_AKR_ADFG = 4000 + v,
        VESSEL_UID = paste0("DOM_V_", 4000 + v),
        HAUL_JOIN = paste0("HB", h_id), SEX = c("1", "2"), LENGTH = c(45, 60),
        SUM_FREQUENCY = f_pair, EXTRAPOLATED_WEIGHT = 2000, NUMB = 1000, SOURCE = "DOMESTIC"
      )
      h_id <- h_id + 1L
    }
  }
  # 2022 Area 520 (Month 2, Q1): Single-haul stratum (H=1, V=1), 60 fish at 75..76 cm
  rows[[length(rows) + 1L]] <- data.table(
    SPECIES = 202, YEAR = 2022L, GEAR = "TRW", AREA2 = 520, AREA = 521,
    MONTH = 2L, QUARTER = 1L, CRUISE = 499L, VES_AKR_ADFG = 4999,
    VESSEL_UID = "DOM_V_4999",
    HAUL_JOIN = paste0("HB", h_id), SEX = c("1", "2"), LENGTH = c(75, 76),
    SUM_FREQUENCY = c(30, 30), EXTRAPOLATED_WEIGHT = 2000, NUMB = 1000, SOURCE = "DOMESTIC"
  )
  rbindlist(rows)
}

boot_obs <- mk_clustered_data()
boot_catch <- rbindlist(list(
  data.table(SPECIES = "PCOD", TONS = 1000, MONTH_WED = "01", GEAR = "TRW", YEAR = 2021L, AREA = 517, SOURCE = "DOMESTIC"),
  data.table(SPECIES = "PCOD", TONS = 500,  MONTH_WED = "01", GEAR = "TRW", YEAR = 2022L, AREA = 517, SOURCE = "DOMESTIC"),
  data.table(SPECIES = "PCOD", TONS = 500,  MONTH_WED = "02", GEAR = "TRW", YEAR = 2022L, AREA = 521, SOURCE = "DOMESTIC")
))
boot_ages <- rbindlist(list(
  data.table(YEAR = 2021L, MONTH = "01", SPECIES = 202, CRUISE = rep(301:306, each = 10),
             VESSEL = rep(3001:3006, each = 10), GEAR = "TRW", NMFS_AREA = 517,
             HAUL_JOIN = paste0("HB", rep(1:6, each = 10)), SEX = rep(c("F", "M"), 30),
             LENGTH = rep(c(45, 60), 30), AGE = rep(c(4L, 6L), 30), SOURCE = "DOMESTIC"),
  data.table(YEAR = 2022L, MONTH = "01", SPECIES = 202, CRUISE = rep(401:406, each = 10),
             VESSEL = rep(4001:4006, each = 10), GEAR = "TRW", NMFS_AREA = 517,
             HAUL_JOIN = paste0("HB", rep(13:18, each = 10)), SEX = rep(c("F", "M"), 30),
             LENGTH = rep(c(45, 60, 75, 76), 15), AGE = rep(c(4L, 6L, 8L, 9L), 15), SOURCE = "DOMESTIC")
))
boot_avwt <- build_avewt_hierarchy(boot_obs)

t0 <- proc.time()[["elapsed"]]
boot_res1 <- compute_catch_compositions(
  all_length_dt = boot_obs,
  catch_dt      = boot_catch,
  avwt_tables   = boot_avwt,
  species       = 202,
  SEX           = FALSE,
  min_lengths   = 10L,
  len_bins      = seq(0.5, 89.5, 1),
  AGE           = TRUE,
  age_dt        = boot_ages,
  min_age       = 1L,
  max_age       = 12L,
  boot_ess      = TRUE,
  boot_n        = 500L,
  boot_seed     = 202412L
)
elapsed_sec <- proc.time()[["elapsed"]] - t0

# 1. Verify seed reproducibility
boot_res2 <- compute_catch_compositions(
  all_length_dt = boot_obs, catch_dt = boot_catch, avwt_tables = boot_avwt,
  species = 202, SEX = FALSE, min_lengths = 10L, len_bins = seq(0.5, 89.5, 1),
  AGE = TRUE, age_dt = boot_ages, min_age = 1L, max_age = 12L,
  boot_ess = TRUE, boot_n = 500L, boot_seed = 202412L
)
assert_near(unique(boot_res1$length_single$BootESS), unique(boot_res2$length_single$BootESS),
            label = "Bootstrap seed reproducibility")

# 2. Verify Option A preserves unbiased 50% catch share in H=1 stratum (75..76cm -> bins 74.5 & 75.5)
assert_near(
  sum(boot_res1$length_single[YEAR == 2022 & LENGTH %in% c(74.5, 75.5), FREQ]),
  0.50,
  label = "Option A H=1 stratum preserves exact 50% catch mean"
)

# 3. Verify borrowed DEFF for 2022 H=1 stratum (Area 520) borrowed the high DEFF (> 10) from (2022, TRW, Q1)!
deff_2021 <- boot_res1$borrowed_deff[YEAR == 2021, DEFF_BORROW]
deff_2022_h1 <- boot_res1$borrowed_deff[YEAR == 2022 & AREA2 == 520, DEFF_BORROW]
stopifnot(abs(deff_2021 - 1.0) < 0.05, deff_2022_h1 > 10.0)

# 4. Verify BootESS responds dramatically to vessel-level clustering & Option A H=1 borrowing:
ess_2021 <- unique(boot_res1$length_single[YEAR == 2021, BootESS])
ess_2022 <- unique(boot_res1$length_single[YEAR == 2022, BootESS])
# In 2021 (rho=0, 600 independent-equivalent fish): BootESS ~ 500..700
# In 2022 (strong vessel clustering + H=1 borrowed overdispersion): BootESS << 100!
stopifnot(ess_2021 > 400, ess_2022 < 100, ess_2022 > 1)

# 5. Verify coupled Age BootESS is finite & positive, and SEX = TRUE bootstrap also succeeds
stopifnot(all(is.finite(boot_res1$age_single$BootESS)), all(boot_res1$age_single$BootESS > 0))

boot_sex <- compute_catch_compositions(
  all_length_dt = boot_obs, catch_dt = boot_catch, avwt_tables = boot_avwt,
  species = 202, SEX = TRUE, min_lengths = 10L, len_bins = seq(0.5, 89.5, 1),
  AGE = TRUE, age_dt = boot_ages, min_age = 1L, max_age = 12L,
  boot_ess = TRUE, boot_n = 200L, boot_seed = 99L
)
stopifnot(all(is.finite(boot_sex$length_single$BootESS)), all(is.finite(boot_sex$age_single$BootESS)))

cat(sprintf(
  "[PASS] 3-stage bootstrap verified in %.2fs (500 reps + coupled ALK): 2021 SRS BootESS=%.1f (DEFF=%.2f) vs 2022 Clustered+H1 BootESS=%.1f (Borrowed DEFF=%.2f).\n",
  elapsed_sec, ess_2021, deff_2021, ess_2022, deff_2022_h1
))
stopifnot(is.function(FMA_ISS))
cat("[PASS] All catch-weighted length & age composition mathematical tests passed.\n")
