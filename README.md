# fmacomp

**Catch-Weighted Fishery Length & Age Compositions with 3-Stage Bootstrap Input Sample Sizes (`BootESS`)**

`fmacomp` constructs catch-representative domestic and foreign North Pacific fishery length compositions, optional hierarchical Age-Length Key (ALK) marginal age compositions, and 3-stage hierarchical bootstrap Input Sample Sizes (`BootESS`) for Stock Synthesis (SS3) and related stock assessment models using NOAA/AFSC (`NORPAC` / `OBSINT`) and AKFIN (`COUNCIL`) Oracle databases.

![Pipeline Schema](docs/age_comp_bootstrap_schema.png)

## Installation

```r
# Install from GitHub using remotes or pak:
# install.packages("remotes")
remotes::install_github("afsc-assessments/fmacomp")
```

## Key Features

- **Unbiased Two-Stage Catch Weighting**: Deduplicates at-sea hauls (`HAUL_UID`) before summing `EXTRAPOLATED_NUMBER` (`NUMB`) and `EXTRAPOLATED_WEIGHT`, eliminating multi-bin haul weighting bias across strata, gears, and eras.
- **Historical & Modern Port Integration (`PORT = TRUE`)**: Harmonizes Foreign (1977–1990), Domestic At-Sea, and Shoreside Port Eras A–D (`<=1998`, `1999–2007`, `2008–2010`, `>=2011`) using collapsed fish tickets, an $O(N \log M)$ `data.table` rolling nearest-date join (`fuzzy_dates_dt()`), and `norpac_views.atl_landing_mgm_id`.
- **Configurable `min_lengths` & `len_bins`**: Supports user-specified minimum stratum sample sizes and direct Stock Synthesis length-bin vectors (`seq(0.5, 119.5, 1)`, `seq(4, 109, 3)`, or `NULL` for `1:max_len`).
- **Annual & By-Gear ALK Age Compositions (`AGE = TRUE`)**: Projects unbinned **1-cm** catch-weighted length compositions through a hierarchical observer Age-Length Key with configurable `min_age` and plus-group `max_age`.
- **3-Stage Bootstrap ISS (`boot_ess = TRUE`)**: Resamples `Vessel -> Haul -> Fish/Otolith` and applies Option A centered Dirichlet-Multinomial variance borrowing on single-vessel/single-haul ($V_s = 1 / H_s = 1$) strata to compute McAllister–Ianelli Harmonic Mean (`BootESS`) and Variance-Ratio (`BootESS_VR`) Input Sample Sizes.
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

## Documentation

- Full HTML technical guide & mathematical specification: [`docs/FMA_ISS_Guide.html`]( https://afsc-assessments.github.io/fmacomp/FMA_ISS_Guide.html) 
- Confidentiality & credential setup guide: [`SECURITY.md`](SECURITY.md)

---

## NOAA Disclaimer

This repository is a scientific product and is not official communication of the National Oceanic and Atmospheric Administration, or the United States Department of Commerce. All NOAA GitHub project code is provided on an "as is" basis and the user assumes responsibility for its use. Any claims against the Department of Commerce or Department of Commerce bureaus stemming from the use of this GitHub project will be governed by all applicable Federal law. Any reference to specific commercial products, processes, or services by service mark, trademark, manufacturer, or otherwise, does not constitute or imply their endorsement, recommendation or favoring by the Department of Commerce. The Department of Commerce seal and logo, or the seal and logo of a DOC bureau, shall not be used in any manner to imply endorsement of any commercial product or activity by DOC or the United States Government.
