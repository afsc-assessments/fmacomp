# fmacomp

**Catch-Weighted Fishery Length & Age Compositions with 3-Stage Bootstrap Input Sample Sizes (`BootESS`)**

`fmacomp` constructs catch-representative domestic and foreign North Pacific fishery length compositions, optional hierarchical Age-Length Key (ALK) marginal age compositions, and 3-stage hierarchical bootstrap Input Sample Sizes (`BootESS`) for Stock Synthesis (SS3) and related stock assessment models using NOAA/AFSC (`NORPAC` / `OBSINT`) and AKFIN (`COUNCIL`) Oracle databases.

> **Documentation:** [**User's Manual (Operation & Diagnostics)**](https://afsc-assessments.github.io/fmacomp/fmacomp_Users_Manual.html) | [**Technical & Mathematical Guide**](https://afsc-assessments.github.io/fmacomp/FMA_ISS_Guide.html) | [**Security & Credentials (`SECURITY.md`)**](SECURITY.md)

![Pipeline Schema](docs/age_comp_bootstrap_schema.png)

## Installation

```r
# Install from GitHub using remotes or pak (requires Rtools on Windows for C bootstrap kernel):
# install.packages("remotes")
remotes::install_github("afsc-assessments/fmacomp")
```

## Key Features

- **Unbiased Two-Stage Catch Weighting**: Deduplicates at-sea hauls (`HAUL_UID`) before summing `EXTRAPOLATED_NUMBER` (`NUMB`) and `EXTRAPOLATED_WEIGHT`, eliminating multi-bin haul weighting bias across strata, gears, and eras.
- **Historical & Modern Port Integration (`PORT = TRUE`)**: Harmonizes Foreign (1977–1990), Domestic At-Sea, and Shoreside Port Eras A–D (`<=1998`, `1999–2007`, `2008–2010`, `>=2011`) using collapsed fish tickets, an $O(N \log M)$ `data.table` rolling nearest-date join (`fuzzy_dates_dt()`), and `norpac_views.atl_landing_mgm_id`.
- **Configurable `min_lengths` & `len_bins`**: Supports user-specified minimum stratum sample sizes and direct Stock Synthesis length-bin vectors (`seq(0.5, 119.5, 1)`, `seq(4, 109, 3)`, or `NULL` for `1:max_len`).
- **Annual, Kimura–Chikuni IALK, & Pooled ALK Age Compositions (`AGE = TRUE`)**: Projects unbinned **1-cm** catch-weighted length compositions through a hierarchical observer Age-Length Key, with selectable handling (`alk_borrow` & `min_ages`) for unaged or sparse-age years: omit (`"none"`, default), Kimura–Chikuni / Hoenig–Heisey EM deconvolution (`"ialk"`), or multi-year pooled empirical ALK (`"pool"`).
- **Conditional Age-at-Length (`CAAL`) & Conditional Length-at-Age (`CLAA`) (`conditional`)**: Optionally produces Stock Synthesis empirical `CAAL` ($P(A \mid L_{\text{bin}})$, with 3-stage + Option A single-vessel `BootESS` capped at `NSAMP_BIN`) and/or Bayes catch-weighted `CLAA` ($P(L_{\text{bin}} \mid A)$, correcting length-stratified otolith quota bias with continuous `MEAN_LEN_AT_AGE` and coupled `BootESS`) via `conditional = c("none", "caal", "claa", "both")`.
- **Compiled C 3-Stage Bootstrap ISS (`boot_ess = TRUE`)**: Flat Compressed Sparse Row (`CSR`) C kernel (`src/bootstrap_kernel.c`) resamples `Vessel -> Haul -> Fish/Otolith` in a single pass and applies Option A centered Dirichlet-Multinomial variance borrowing on single-vessel/single-haul ($V_s = 1 / H_s = 1$) strata to compute McAllister–Ianelli Harmonic Mean (`BootESS`) and Variance-Ratio (`BootESS_VR`) Input Sample Sizes in seconds.
- **Single-Pull Query Caching (`fma_pull_data()`)**: Pulls era-bounded, pre-aggregated Oracle tables once over VPN so repeated sensitivity runs across `len_bins`, `min_lengths`, `SEX`, or `alk_borrow` run in memory via `FMA_ISS(raw_data = ...)`.
- **Built-In Assessment QA Diagnostics & 6-Panel Visual Dashboard (`fma_diagnose()`, `fma_plot_diagnostics()`)**: Reports `BootESS` Monte Carlo precision (`BootESS_MC_CV`), bin-level 95% bootstrap envelopes (`CI_LO`, `CI_HI`), realized cluster design effects (`DEFF_REALIZED`, `ESS_PER_HAUL`), age-vs-length bottleneck classification (`AGE_TO_LEN_ESS`), catch-reweighting Total Variation Distance (`TVD_WT`), `AVEWT` imputation tier shares (`AVEWT_GEAR_PROP`), and renders a self-contained 6-panel QA dashboard in one function call.
- **Zero-Plaintext Credentials & MSA Confidentiality**: Connects via OS Credential Manager (`keyring`) using `fma_connect_afsc()` and `fma_connect_akfin()`, and provides `fma_screen_summary()` for Magnuson-Stevens Act Rule-of-Three screening.

## Quick Start

```r
library(fmacomp)

# Authenticate via OS Credential Manager (keyring) in an interactive R session
Sys.setenv(FMA_DATA_MODE = "confidential")
afsc  <- fma_connect_afsc()
akfin <- fma_connect_akfin()

comp <- FMA_ISS(
  species           = 202,
  species_catch     = "PCOD",
  for_species_catch = "PACIFIC COD",
  sp_area           = "BS",
  ly                = 2024,
  SEX               = FALSE,
  PORT              = TRUE,
  min_lengths       = 10L,
  len_bins          = seq(0.5, 119.5, 1),
  AGE               = TRUE,
  min_age           = 0L,
  max_age           = 20L,
  boot_ess          = TRUE,
  boot_n            = 500L,
  boot_seed         = 2024L,
  afsc_con          = afsc,
  akfin_con         = akfin
)

DBI::dbDisconnect(afsc)
DBI::dbDisconnect(akfin)
```

## Fast Multi-Run & Sensitivity Workflow (`fma_pull_data()`)

When working over VPN or evaluating multiple binning, sample-size, or ALK configurations, pull the raw tables from Oracle **once** with `fma_pull_data()` and pass `raw_data` into `FMA_ISS()`:

```r
library(fmacomp)
Sys.setenv(FMA_DATA_MODE = "confidential")

# Optional: increase Oracle Instant Client fetch buffer over VPN (10 MB)
afsc  <- fma_connect_afsc(FetchBufferSize = 10485760)
akfin <- fma_connect_akfin(FetchBufferSize = 10485760)

# 1. Pull from Oracle once:
pcod_raw <- fma_pull_data(
  species           = 202,
  species_catch     = "PCOD",
  for_species_catch = "PACIFIC COD",
  sp_area           = "BS",
  ly                = 2024,
  PORT              = TRUE,
  AGE               = TRUE,
  afsc_con          = afsc,
  akfin_con         = akfin
)

DBI::dbDisconnect(afsc)
DBI::dbDisconnect(akfin)

# 2. Run or test alternative settings in seconds with zero extra DB queries:
comp_base <- FMA_ISS(
  raw_data    = pcod_raw,
  SEX         = FALSE,
  min_lengths = 10L,
  len_bins    = seq(0.5, 119.5, 1),
  AGE         = TRUE,
  boot_n      = 500L,
  boot_seed   = 2024L
)

# Kimura-Chikuni EM Iterated ALK ("ialk") for years with < 25 aged otoliths (including 0):
comp_ialk <- FMA_ISS(
  raw_data    = pcod_raw,
  SEX         = FALSE,
  min_lengths = 10L,
  len_bins    = seq(0.5, 119.5, 1),
  AGE         = TRUE,
  alk_borrow  = "ialk",
  min_ages    = 25L,
  boot_n      = 500L,
  boot_seed   = 2024L
)

# 3. Optional: also generate Stock Synthesis CAAL P(A|L) and Catch-Weighted CLAA P(L|A):
comp_cond <- FMA_ISS(
  raw_data      = pcod_raw,
  SEX           = FALSE,
  min_lengths   = 10L,
  len_bins      = seq(0.5, 118.5, 2),
  AGE           = TRUE,
  conditional   = "both",
  min_cond_samp = 1L,
  boot_n        = 500L,
  boot_seed     = 2024L
)

# 4. Inspect QA tables & render the 6-panel visual QA dashboard:
qa <- fma_plot_diagnostics(
  comp_cond,
  title     = "BS Pacific Cod Fishery QA Dashboard",
  save_path = "outputs/confidential/pcod_qa_dashboard.png"
)
print(qa$length_qa)
print(qa$age_qa)
print(qa$caal_qa)
print(qa$claa_qa)
```

## Documentation

- User's Manual (operation, SS3 workflows, & diagnostic interpretation): [`docs/fmacomp_Users_Manual.html`](https://afsc-assessments.github.io/fmacomp/fmacomp_Users_Manual.html)
- Full HTML technical guide & mathematical specification: [`docs/FMA_ISS_Guide.html`](https://afsc-assessments.github.io/fmacomp/FMA_ISS_Guide.html)
- Confidentiality & credential setup guide: [`SECURITY.md`](SECURITY.md)

---

## NOAA Disclaimer

This repository is a scientific product and is not official communication of the National Oceanic and Atmospheric Administration, or the United States Department of Commerce. All NOAA GitHub project code is provided on an "as is" basis and the user assumes responsibility for its use. Any claims against the Department of Commerce or Department of Commerce bureaus stemming from the use of this GitHub project will be governed by all applicable Federal law. Any reference to specific commercial products, processes, or services by service mark, trademark, manufacturer, or otherwise, does not constitute or imply their endorsement, recommendation or favoring by the Department of Commerce. The Department of Commerce seal and logo, or the seal and logo of a DOC bureau, shall not be used in any manner to imply endorsement of any commercial product or activity by DOC or the United States Government.
