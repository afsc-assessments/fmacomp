---
description: Mandatory confidentiality and credential protection rules for NOAA/AFSC FMA Observer Data development.
---

# FMA Confidential Data & Security Rules (MANDATORY)

This workspace is used to develop R and Python applications for **Fisheries Monitoring and Analysis (FMA) observer data**, which is protected confidential fisheries data (e.g., Magnuson-Stevens Act confidentiality provisions), and connects to authenticated Oracle/ODBC databases (`AFSC`, `NORPAC`, `AKFIN`) and local confidential extracts.

## 1. Zero Credential Exposure
- **NEVER** ask the user to paste passwords, tokens, connection strings with credentials, or Oracle wallet files into chat.
- **NEVER** hardcode usernames with passwords, API keys, or secrets in R scripts, Python modules, Shiny/Streamlit configs, tests, or notebooks.
- **ALWAYS** retrieve database credentials at runtime via **Windows Credential Manager** using R `keyring` (`R/db_connect.R`) or Python `keyring` (`src/fma_sec/credentials.py`).
- **NEVER** attempt to read `.env`, `.Renviron`, Windows Credential Manager entries, `tnsnames.ora`, or wallet files (`*.sso`, `*.p12`), or dump shell environment variables.

## 2. Zero Raw Confidential Data in AI Context
- **NEVER** read, list, search, copy, or inspect files inside `data/confidential/`, `data/raw/`, `data/cache/`, `outputs/confidential/`, or `Downloads/`.
- **NEVER** execute live queries against production/confidential Oracle databases (`AFSC`, `NORPAC`, `AKFIN`) or run scripts with `FMA_DATA_MODE=confidential` from agent terminal tools.
- **ALWAYS** develop, debug, and run automated tests against **synthetic mock datasets** in `data/synthetic/` (`FMA_DATA_MODE=synthetic`).
- If a schema change or edge case is needed for development, ask the user for **column names and data types only** (never raw observer rows, vessel names/IDs, permit numbers, processor IDs, or exact haul coordinates) and update `scripts/generate_synthetic_data.R` / `scripts/generate_synthetic_data.py`.

## 3. Application Confidentiality Safeguards (MSA / Rule of Three)
- Any application view, export, summary table, map, or API endpoint intended for non-confidential release or screen sharing **must** pass through confidentiality screening (e.g., requiring >= 3 distinct vessels AND >= 3 distinct processors/permits per stratum before displaying catch, effort, bycatch, or spatial cell values; see `R/confidentiality.R` and `src/fma_sec/confidentiality.py`).
- Unredacted or haul/vessel-level outputs generated during local user sessions must write exclusively to `outputs/confidential/`.
- Never log raw query parameters containing vessel/permit identifiers or row-level data to `.log` files or stdout.
