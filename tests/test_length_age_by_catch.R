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
if (dir.exists("R") && length(list.files("R", pattern = "\\.[Rr]$")) > 0L) {
  for (f in list.files("R", pattern = "\\.[Rr]$", full.names = TRUE)) source(f)
} else {
  library(fmacomp)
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

## -----------------------------------------------------------------------------
## Test 5: Unaged & Sparse-Age Years (`alk_borrow = "none"`, `"ialk"`, `"pool"`)
## -----------------------------------------------------------------------------
# Reference years 2021 & 2022 have aged otoliths across 3 distinct cohorts:
#   - Age 3 (~35 cm), Age 6 (~54 cm, dominant 70% historical cohort!), Age 10 (~76 cm)
# Target year 2023 has ZERO otoliths (`NSAMP_AGE = 0`), and its true catch is:
#   - 75% Age 3 (~35 cm), 0% Age 6 (cohort absent in 2023!), 25% Age 10 (~76 cm)
set.seed(202605L)
ialk_obs_list <- list()
hid5 <- 1L
for (yr in 2021:2023) {
  for (v in 1:4) {
    lens_v <- if (yr < 2023L) {
      c(round(rnorm(12, 35, 2.0)), round(rnorm(42, 54, 2.5)), round(rnorm(6, 76, 2.5)))
    } else {
      c(round(rnorm(45, 35, 2.0)), round(rnorm(15, 76, 2.5)))
    }
    lens_v <- pmax(20L, pmin(95L, as.integer(lens_v)))
    tab_v <- as.data.table(table(LENGTH = lens_v))
    ialk_obs_list[[length(ialk_obs_list) + 1L]] <- data.table(
      SPECIES = 202, YEAR = yr, GEAR = "TRW", AREA2 = 510, AREA = 517,
      MONTH = 2L, QUARTER = 1L, CRUISE = 600L + v, VES_AKR_ADFG = 6000L + v,
      VESSEL_UID = paste0("DOM_V_", 6000L + v),
      HAUL_JOIN = paste0("HI", hid5), SEX = ifelse(as.integer(tab_v$LENGTH) %% 2L == 0L, "1", "2"),
      LENGTH = as.numeric(tab_v$LENGTH), SUM_FREQUENCY = as.numeric(tab_v$N),
      EXTRAPOLATED_WEIGHT = 4000, NUMB = 2000, SOURCE = "DOMESTIC"
    )
    hid5 <- hid5 + 1L
  }
}
ialk_obs <- rbindlist(ialk_obs_list)
ialk_catch <- data.table(
  SPECIES = "PCOD", TONS = c(1000, 1000, 1000), MONTH_WED = "02",
  GEAR = "TRW", YEAR = 2021:2023, AREA = 517, SOURCE = "DOMESTIC"
)

# Otoliths ONLY in 2021 and 2022 (zero in 2023!), including overlap lengths around 44-46 cm
ialk_ages <- rbindlist(lapply(2021:2022, function(yr) {
  a_vec <- c(rep(3L, 50), rep(6L, 180), rep(10L, 40))
  mu_vec <- ifelse(a_vec == 3L, 35, ifelse(a_vec == 6L, 54, 76))
  l_vec <- pmax(20L, pmin(95L, as.integer(round(rnorm(length(a_vec), mu_vec, 2.3)))))
  v_vec <- sample(1:4, length(a_vec), replace = TRUE)
  data.table(
    YEAR = yr, MONTH = "02", SPECIES = 202, CRUISE = 600L + v_vec,
    VESSEL = 6000L + v_vec, GEAR = "TRW", NMFS_AREA = 517,
    HAUL_JOIN = paste0("HI_A_", yr, "_", v_vec),
    SEX = ifelse(l_vec %% 2L == 0L, "F", "M"),
    LENGTH = l_vec, AGE = a_vec, SOURCE = "DOMESTIC"
  )
}))
ialk_avwt <- build_avewt_hierarchy(ialk_obs)

# Option 1 (default `alk_borrow = "none"`): 2023 must be omitted from age_single
res_opt1 <- compute_catch_compositions(
  all_length_dt = ialk_obs, catch_dt = ialk_catch, avwt_tables = ialk_avwt,
  species = 202, SEX = FALSE, min_lengths = 10L, AGE = TRUE, age_dt = ialk_ages,
  min_age = 1L, max_age = 12L, alk_borrow = "none", boot_ess = TRUE, boot_n = 150L, boot_seed = 77L
)
stopifnot(identical(sort(unique(res_opt1$age_single$YEAR)), c(2021L, 2022L)))
stopifnot(all(res_opt1$age_single$ALK_METHOD == "annual"))

# Option 2 (`alk_borrow = "ialk"`): 2023 estimated via Kimura-Chikuni EM without cohort smearing!
res_opt2 <- compute_catch_compositions(
  all_length_dt = ialk_obs, catch_dt = ialk_catch, avwt_tables = ialk_avwt,
  species = 202, SEX = FALSE, min_lengths = 10L, AGE = TRUE, age_dt = ialk_ages,
  min_age = 1L, max_age = 12L, alk_borrow = "ialk", boot_ess = TRUE, boot_n = 150L, boot_seed = 77L
)
af23_ialk <- res_opt2$age_single[YEAR == 2023L]
stopifnot(nrow(af23_ialk) == 12L, unique(af23_ialk$ALK_METHOD) == "ialk", unique(af23_ialk$NSAMP_AGE) == 0L)
assert_near(sum(af23_ialk$FREQ), 1.0, label = "IALK 2023 FREQ sum = 1")
stopifnot(
  abs(af23_ialk[AGE == 3L, FREQ] - 0.75) < 0.04,
  af23_ialk[AGE == 6L, FREQ] < 0.02,
  abs(af23_ialk[AGE == 10L, FREQ] - 0.25) < 0.04,
  all(is.finite(af23_ialk$BootESS)), all(af23_ialk$BootESS > 0)
)

# Option 4 (`alk_borrow = "pool"`): 2023 estimated via multi-year pooled forward ALK + SEX=TRUE check
res_opt4 <- compute_catch_compositions(
  all_length_dt = ialk_obs, catch_dt = ialk_catch, avwt_tables = ialk_avwt,
  species = 202, SEX = FALSE, min_lengths = 10L, AGE = TRUE, age_dt = ialk_ages,
  min_age = 1L, max_age = 12L, alk_borrow = "pool", boot_ess = TRUE, boot_n = 150L, boot_seed = 77L
)
af23_pool <- res_opt4$age_single[YEAR == 2023L]
stopifnot(nrow(af23_pool) == 12L, unique(af23_pool$ALK_METHOD) == "pool", unique(af23_pool$NSAMP_AGE) == 0L)
assert_near(sum(af23_pool$FREQ), 1.0, label = "Pooled ALK 2023 FREQ sum = 1")
stopifnot(all(is.finite(af23_pool$BootESS)), all(af23_pool$BootESS > 0))

# Sexed (`SEX = TRUE`) + `min_ages = Inf` (force sparse-species borrowing across all years)
res_opt2_sex <- compute_catch_compositions(
  all_length_dt = ialk_obs, catch_dt = ialk_catch, avwt_tables = ialk_avwt,
  species = 202, SEX = TRUE, min_lengths = 10L, AGE = TRUE, age_dt = ialk_ages,
  min_age = 1L, max_age = 12L, alk_borrow = "ialk", min_ages = Inf,
  boot_ess = TRUE, boot_n = 100L, boot_seed = 88L
)
assert_near(sum(res_opt2_sex$age_single[YEAR == 2023L, FREQ]), 1.0, label = "Sexed IALK 2023 FREQ sum = 1")
stopifnot(all(res_opt2_sex$age_single$ALK_METHOD == "ialk"), all(is.finite(res_opt2_sex$age_single$BootESS)))

cat(sprintf(
  "[PASS] Unaged-year ALK options verified: 2023 IALK (Age3=%.3f, Age6=%.3f, Age10=%.3f, BootESS=%.1f) vs Pool (BootESS=%.1f).\n",
  af23_ialk[AGE == 3L, FREQ], af23_ialk[AGE == 6L, FREQ], af23_ialk[AGE == 10L, FREQ],
  unique(af23_ialk$BootESS), unique(af23_pool$BootESS)
))

## -----------------------------------------------------------------------------
## Test 6: Compiled C Kernel (`R2b`) vs Pure-R CSR (`R1`) Exact Equivalence
##         + `raw_data` Passthrough + Large-Scale Throughput Benchmark
## -----------------------------------------------------------------------------
if (has_c_bootstrap_kernel()) {
  for (mode_chk in c("none", "pool", "ialk")) {
    for (sex_chk in c(FALSE, TRUE)) {
      options(fmacomp.use_c = TRUE)
      out_c <- compute_catch_compositions(
        all_length_dt = ialk_obs, catch_dt = ialk_catch, avwt_tables = ialk_avwt,
        species = 202, SEX = sex_chk, min_lengths = 10L, len_bins = seq(20.5, 95.5, 1),
        AGE = TRUE, age_dt = ialk_ages, min_age = 1L, max_age = 12L,
        alk_borrow = mode_chk, boot_ess = TRUE, boot_n = 80L, boot_seed = 4242L
      )
      options(fmacomp.use_c = FALSE)
      out_r <- compute_catch_compositions(
        all_length_dt = ialk_obs, catch_dt = ialk_catch, avwt_tables = ialk_avwt,
        species = 202, SEX = sex_chk, min_lengths = 10L, len_bins = seq(20.5, 95.5, 1),
        AGE = TRUE, age_dt = ialk_ages, min_age = 1L, max_age = 12L,
        alk_borrow = mode_chk, boot_ess = TRUE, boot_n = 80L, boot_seed = 4242L
      )
      options(fmacomp.use_c = TRUE)
      assert_near(out_c$length_single$BootESS, out_r$length_single$BootESS, tol = 1e-10,
                  label = paste("C == R Length BootESS", mode_chk, sex_chk))
      assert_near(out_c$age_single$BootESS, out_r$age_single$BootESS, tol = 1e-10,
                  label = paste("C == R Age BootESS", mode_chk, sex_chk))
    }
  }
  cat("[PASS] Compiled C bootstrap kernel matches pure-R CSR engine (< 1e-10) across all modes & sexes.\n")
}

# Verify `FMA_ISS(raw_data = ...)` in-memory passthrough skips Oracle cleanly
raw_mock <- structure(
  list(all_length_dt = ialk_obs, catch_dt = ialk_catch, avwt_tables = ialk_avwt,
       age_dt = ialk_ages, species = 202),
  class = "fma_raw_data"
)
res_from_raw <- FMA_ISS(
  raw_data = raw_mock, SEX = FALSE, min_lengths = 10L, AGE = TRUE,
  min_age = 1L, max_age = 12L, alk_borrow = "ialk", boot_ess = TRUE, boot_n = 150L, boot_seed = 77L
)
assert_near(res_from_raw$age_single$FREQ, res_opt2$age_single$FREQ, label = "FMA_ISS(raw_data=...) parity")

## -----------------------------------------------------------------------------
## Test 7: Diagnostics 1-6 (`BootESS_MC_CV`, Bin Envelopes, `AVEWT_TIER`,
##         `TVD_WT` / `MEAN_LEN_SHIFT`, and `fma_diagnose()`)
## -----------------------------------------------------------------------------
# 7a. Verify exact Type-7 quantile parity in calc_iss_from_replicates()
set.seed(1234L)
P_sim <- matrix(stats::rgamma(10L * 123L, shape = 2.0, rate = 1.0), nrow = 10L, ncol = 123L)
P_sim <- sweep(P_sim, 2L, colSums(P_sim), "/")
P_sim[10L, ] <- 0.0
p_hat_sim <- rowMeans(P_sim)
iss_sim <- calc_iss_from_replicates(p_hat_sim, P_sim)
q_ref <- apply(P_sim, 1L, stats::quantile, probs = c(0.025, 0.975), type = 7, names = FALSE)
assert_near(iss_sim$ci_lo, q_ref[1L, ], tol = 1e-12, label = "Quickselect CI_LO == quantile(0.025)")
assert_near(iss_sim$ci_hi, q_ref[2L, ], tol = 1e-12, label = "Quickselect CI_HI == quantile(0.975)")
stopifnot(is.finite(iss_sim$mc_cv), iss_sim$mc_cv > 0)

# 7b. Verify bootstrap columns & invariants on res_opt2 and res_opt2_sex
for (tbl in list(res_opt2$length_single, res_opt2$length_by_gear, res_opt2$age_single, res_opt2$age_by_gear)) {
  stopifnot(
    all(c("BootESS_MC_CV", "BOOT_MEAN", "BOOT_SD", "CI_LO", "CI_HI") %in% names(tbl)),
    all(is.finite(tbl$BootESS_MC_CV) & tbl$BootESS_MC_CV > 0),
    all(tbl$CI_LO <= tbl$BOOT_MEAN + 1e-12 & tbl$BOOT_MEAN <= tbl$CI_HI + 1e-12),
    all(tbl$CI_LO >= -1e-12 & tbl$CI_HI <= 1.0 + 1e-12),
    all(tbl$BOOT_SD >= 0)
  )
}
assert_near(
  res_opt2$length_single[, sum(BOOT_MEAN), by = YEAR]$V1,
  rep(1.0, 3L), tol = 1e-10, label = "Length BOOT_MEAN sums to 1"
)
assert_near(
  res_opt2$age_single[, sum(BOOT_MEAN), by = YEAR]$V1,
  rep(1.0, 3L), tol = 1e-10, label = "Age BOOT_MEAN sums to 1"
)

# 7c. Verify catch_coverage Diagnostic 5 columns (AVEWT_TIER & Catch-Weighting Shift)
cc2 <- res_opt2$catch_coverage
stopifnot(
  all(c("AVEWT_EXACT_PROP", "AVEWT_GEAR_PROP", "MEAN_LEN_WT", "MEAN_LEN_RAW",
        "MEAN_LEN_SHIFT", "TVD_WT") %in% names(cc2)),
  all(cc2$AVEWT_EXACT_PROP >= 0 & cc2$AVEWT_EXACT_PROP <= cc2$AVEWT_GEAR_PROP + 1e-12),
  all(cc2$AVEWT_GEAR_PROP <= 1.0 + 1e-12),
  all(cc2$TVD_WT >= 0 & cc2$TVD_WT <= 1.0)
)
assert_near(cc2$MEAN_LEN_WT - cc2$MEAN_LEN_RAW, cc2$MEAN_LEN_SHIFT, tol = 1e-12, label = "MEAN_LEN_SHIFT identity")

# 7d. Verify fma_diagnose() on AGE=TRUE (unsexed & sexed) and AGE=FALSE (2-element list)
diag_age_unsex <- fma_diagnose(res_opt2)
diag_age_sex   <- fma_diagnose(res_opt2_sex)
res_len_only   <- compute_catch_compositions(
  all_length_dt = ialk_obs, catch_dt = ialk_catch, avwt_tables = ialk_avwt,
  species = 202, SEX = FALSE, min_lengths = 10L, AGE = FALSE,
  boot_ess = TRUE, boot_n = 80L, boot_seed = 77L
)
diag_len_only  <- fma_diagnose(res_len_only)

stopifnot(
  inherits(diag_age_unsex, "fma_diagnostics"),
  nrow(diag_age_unsex$length_qa) == 3L,
  nrow(diag_age_unsex$age_qa) == 3L,
  all(diag_age_unsex$length_qa$DEFF_REALIZED > 0),
  all(diag_age_unsex$length_qa$ESS_PER_HAUL > 0),
  all(diag_age_unsex$age_qa$BOTTLENECK %in% c("OTOLITH_SAMPLING", "BALANCED", "LENGTH_CLUSTERING")),
  grepl("BORROWED_ALK\\(ialk\\)", diag_age_unsex$age_qa[YEAR == 2023L, QA_FLAG]),
  nrow(diag_age_sex$length_qa) == 3L,
  nrow(diag_age_sex$age_qa) == 3L,
  is.null(diag_len_only$age_qa),
  nrow(diag_len_only$length_qa) == 3L
)
cat("[PASS] Diagnostics 1-6 (BootESS_MC_CV, 95% CI envelopes, AVEWT tiers, TVD_WT, fma_diagnose) verified.\n")

## -----------------------------------------------------------------------------
## Test 8: Conditional Age-at-Length (`CAAL`) & Conditional Length-at-Age (`CLAA`)
##         + C vs. Pure-R CSR Exact Parity + `fma_diagnose()` Extensions
## -----------------------------------------------------------------------------
bins_cond <- seq(20.5, 95.5, 2)
res_cond_both <- compute_catch_compositions(
  all_length_dt = ialk_obs, catch_dt = ialk_catch, avwt_tables = ialk_avwt,
  species = 202, SEX = FALSE, min_lengths = 10L, len_bins = bins_cond,
  AGE = TRUE, age_dt = ialk_ages, min_age = 1L, max_age = 12L,
  alk_borrow = "ialk", conditional = "both", min_cond_samp = 1L,
  boot_ess = TRUE, boot_n = 120L, boot_seed = 31415L
)

# 8a. CAAL invariants: rows sum to 1 per (YEAR, LENGTH), only aged years (2021-2022), 0 < BootESS <= NSAMP_BIN
caal_s <- res_cond_both$caal_single
stopifnot(
  !is.null(caal_s) && nrow(caal_s) > 0L,
  identical(sort(unique(caal_s$YEAR)), c(2021L, 2022L)),
  all(is.finite(caal_s$BootESS) & caal_s$BootESS > 0 & caal_s$BootESS <= caal_s$NSAMP_BIN + 1e-10),
  all(caal_s$BOOT_POS_PROP > 0 & caal_s$BOOT_POS_PROP <= 1.0),
  all(caal_s$CI_LO <= caal_s$BOOT_MEAN + 1e-12 & caal_s$BOOT_MEAN <= caal_s$CI_HI + 1e-12)
)
assert_near(
  caal_s[, sum(FREQ), by = .(YEAR, LENGTH)]$V1,
  rep(1.0, nrow(unique(caal_s[, .(YEAR, LENGTH)]))),
  tol = 1e-12, label = "CAAL FREQ sums to 1 within each (YEAR, LENGTH)"
)

# 8b. CLAA invariants: rows sum to 1 per (YEAR, AGE) across all 3 years (including unaged 2023 IALK!)
claa_s <- res_cond_both$claa_single
stopifnot(
  !is.null(claa_s) && nrow(claa_s) > 0L,
  identical(sort(unique(claa_s$YEAR)), c(2021L, 2022L, 2023L)),
  unique(claa_s[YEAR == 2023L, ALK_METHOD]) == "ialk",
  all(is.finite(claa_s$BootESS) & claa_s$BootESS > 0),
  all(is.finite(claa_s$MEAN_LEN_AT_AGE) & claa_s$MEAN_LEN_AT_AGE > 20)
)
assert_near(
  claa_s[, sum(FREQ), by = .(YEAR, AGE)]$V1,
  rep(1.0, nrow(unique(claa_s[, .(YEAR, AGE)]))),
  tol = 1e-12, label = "CLAA FREQ sums to 1 within each (YEAR, AGE)"
)
# Verify Bayes marginal identities:
# (1) CATCH_AGE_PROP equals marginal age_single$FREQ across all years:
assert_near(
  unique(claa_s[, .(YEAR, AGE, CATCH_AGE_PROP)])$CATCH_AGE_PROP,
  res_cond_both$age_single[ paste(YEAR, AGE) %in% unique(paste(claa_s$YEAR, claa_s$AGE)) ]$FREQ,
  tol = 1e-10, label = "CLAA CATCH_AGE_PROP == marginal age_single$FREQ"
)
# (2) In 2023 IALK (where every 1-cm catch length has positive support), sum_a pi_a * P(L_k | A_a) == length_single$FREQ!
recon_lf23 <- claa_s[YEAR == 2023L, .(FREQ_RECON = sum(CATCH_AGE_PROP * FREQ)), by = .(LENGTH)]
data.table::setorder(recon_lf23, LENGTH)
assert_near(
  recon_lf23$FREQ_RECON,
  res_cond_both$length_single[YEAR == 2023L]$FREQ,
  tol = 1e-6, label = "Bayes CLAA 2023 marginal length reconstruction == length_single"
)
# Verify mean length-at-age increases monotonically across synthetic cohorts (Age 3 < Age 6 < Age 10)
mu21 <- unique(claa_s[YEAR == 2021L & AGE %in% c(3L, 6L, 10L), .(AGE, MEAN_LEN_AT_AGE)])
data.table::setorder(mu21, AGE)
stopifnot(all(diff(mu21$MEAN_LEN_AT_AGE) > 10))

# 8c. Exact C vs. Pure-R CSR parity (< 1e-10) on CAAL & CLAA across modes & sexes
if (has_c_bootstrap_kernel()) {
  for (mode_c in c("none", "pool", "ialk")) {
    for (sex_c in c(FALSE, TRUE)) {
      options(fmacomp.use_c = TRUE)
      cc_out <- compute_catch_compositions(
        all_length_dt = ialk_obs, catch_dt = ialk_catch, avwt_tables = ialk_avwt,
        species = 202, SEX = sex_c, min_lengths = 10L, len_bins = seq(20.5, 95.5, 5),
        AGE = FALSE, age_dt = ialk_ages, min_age = 1L, max_age = 12L,
        alk_borrow = mode_c, conditional = "both", min_cond_samp = 1L,
        boot_ess = TRUE, boot_n = 60L, boot_seed = 9090L
      )
      options(fmacomp.use_c = FALSE)
      cr_out <- compute_catch_compositions(
        all_length_dt = ialk_obs, catch_dt = ialk_catch, avwt_tables = ialk_avwt,
        species = 202, SEX = sex_c, min_lengths = 10L, len_bins = seq(20.5, 95.5, 5),
        AGE = FALSE, age_dt = ialk_ages, min_age = 1L, max_age = 12L,
        alk_borrow = mode_c, conditional = "both", min_cond_samp = 1L,
        boot_ess = TRUE, boot_n = 60L, boot_seed = 9090L
      )
      options(fmacomp.use_c = TRUE)
      assert_near(cc_out$caal_single$BootESS, cr_out$caal_single$BootESS, tol = 1e-10,
                  label = paste("C == R CAAL BootESS", mode_c, sex_c))
      assert_near(cc_out$caal_by_gear$BootESS, cr_out$caal_by_gear$BootESS, tol = 1e-10,
                  label = paste("C == R CAAL Gear BootESS", mode_c, sex_c))
      assert_near(cc_out$claa_single$BootESS, cr_out$claa_single$BootESS, tol = 1e-10,
                  label = paste("C == R CLAA BootESS", mode_c, sex_c))
      assert_near(cc_out$claa_by_gear$BootESS, cr_out$claa_by_gear$BootESS, tol = 1e-10,
                  label = paste("C == R CLAA Gear BootESS", mode_c, sex_c))
    }
  }
}

# 8d. Verify fma_diagnose() populates `$caal_qa` and `$claa_qa`
diag_cond <- fma_diagnose(res_cond_both)
stopifnot(
  !is.null(diag_cond$caal_qa) && nrow(diag_cond$caal_qa) == 2L,
  !is.null(diag_cond$claa_qa) && nrow(diag_cond$claa_qa) == 3L,
  all(diag_cond$caal_qa$DEFF_CAAL >= 1.0 - 1e-8),
  grepl("BORROWED_ALK\\(ialk\\)", diag_cond$claa_qa[YEAR == 2023L, QA_FLAG])
)
cat("[PASS] Conditional Age-at-Length (CAAL) & Conditional Length-at-Age (CLAA) + C/R parity verified.\n")

## -----------------------------------------------------------------------------
## Test 9: Self-Contained 6-Panel Visual QA Dashboard (`fma_plot_diagnostics()`)
##         Across AGE=TRUE (Unsexed & Sexed), AGE=FALSE, boot_ess=FALSE, & PNG/PDF
## -----------------------------------------------------------------------------
assert_near(
  res_cond_both$length_single[, sum(FREQ_RAW), by = YEAR]$V1,
  rep(1.0, 3L), tol = 1e-12, label = "FREQ_RAW sums to 1 per year"
)

tmp_png1 <- file.path(tempdir(), "fma_qa_age_unsex.png")
tmp_png2 <- file.path(tempdir(), "fma_qa_age_sex.png")
tmp_png3 <- file.path(tempdir(), "fma_qa_len_only.png")
tmp_pdf4 <- file.path(tempdir(), "fma_qa_noboot.pdf")
unlink(c(tmp_png1, tmp_png2, tmp_png3, tmp_pdf4))

qa_ret1 <- fma_plot_diagnostics(res_cond_both, title = "Synthetic QA (Unsexed + IALK)", save_path = tmp_png1)
qa_ret2 <- fma_plot_diagnostics(res_opt2_sex, focus_year = 2022L, age_focus_year = 2023L, save_path = tmp_png2)
qa_ret3 <- fma_plot_diagnostics(res_len_only, title = "Length-Only QA", save_path = tmp_png3)
res_noboot <- compute_catch_compositions(
  all_length_dt = ialk_obs, catch_dt = ialk_catch, avwt_tables = ialk_avwt,
  species = 202, SEX = FALSE, min_lengths = 10L, AGE = TRUE, age_dt = ialk_ages,
  boot_ess = FALSE
)
qa_ret4 <- fma_plot_diagnostics(res_noboot, save_path = tmp_pdf4)

stopifnot(
  inherits(qa_ret1, "fma_diagnostics"),
  inherits(qa_ret2, "fma_diagnostics"),
  inherits(qa_ret3, "fma_diagnostics"),
  inherits(qa_ret4, "fma_diagnostics"),
  file.exists(tmp_png1) && file.info(tmp_png1)$size > 5000,
  file.exists(tmp_png2) && file.info(tmp_png2)$size > 5000,
  file.exists(tmp_png3) && file.info(tmp_png3)$size > 5000,
  file.exists(tmp_pdf4) && file.info(tmp_pdf4)$size > 2000
)
unlink(c(tmp_png1, tmp_png2, tmp_png3, tmp_pdf4))
cat("[PASS] 6-panel fma_plot_diagnostics() verified across unsexed, sexed, length-only, no-boot, PNG, & PDF.\n")

stopifnot(is.function(FMA_ISS), is.function(fma_pull_data), is.function(fma_diagnose), is.function(fma_plot_diagnostics))
cat("[PASS] All catch-weighted length & age composition mathematical tests passed.\n")
