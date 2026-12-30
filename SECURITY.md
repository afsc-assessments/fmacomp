# FMA Observer Project — Security & Confidentiality Guide

This workspace is hardened for developing R packages and workflows that access **confidential NOAA/AFSC Fisheries Monitoring and Analysis (FMA) observer data** and authenticated Oracle/ODBC databases (`AFSC`, `NORPAC`, `AKFIN`).

---

## 1. Golden Rules

1. **Never paste passwords or connection strings into AI chat.** Anything entered in chat or printed to an agent-run terminal is transmitted to the model context and stored in conversation logs.
2. **Store passwords only in Windows Credential Manager (`keyring`).** Passwords live encrypted in your Windows user profile — never in `.env`, `.Renviron`, scripts, or Git.
3. **Keep real FMA observer extracts strictly inside `data/confidential/`.** Develop and test with the AI using `data/synthetic/` (`FMA_DATA_MODE=synthetic`).
4. **Never save `.RData` workspace images.** `.Rprofile` disables `.Rhistory` and warns if `.RData` appears; always run R with `--no-save` (and set *Save workspace to `.RData` on exit: Never* in RStudio/Positron).

---

## 2. One-Time Antigravity App Settings Check

Open **Antigravity Settings** and verify these workspace boundaries are active:

- **Agent Gitignore Access**: **Disabled** *(prevents AI file/search tools from reading gitignored files)* — or enable **Strict Mode**.
- **Agent Non-Workspace File Access**: **Disabled** *(prevents reading files outside this project folder such as global `.Renviron`, SSH keys, or Oracle wallets)*.
- Verify your Antigravity account/plan complies with NOAA/AFSC IT and Magnuson-Stevens Act (MSA) rules for development tooling. Even with compliant accounts, raw confidential observer records are blocked from AI context in this workspace.

---

## 3. One-Time Password Setup (Run Outside AI Chat)

Open **your own external terminal** (Windows PowerShell, RStudio, or Positron — **not** this AI chat) and store your database credentials in Windows Credential Manager:

### From R (RStudio / Positron Console)
```r
install.packages(c("keyring", "DBI", "odbc"))
source("scripts/setup_credentials.R")

setup_fma_credential("afsc")   # Prompts in masked OS password dialog
setup_fma_credential("akfin")  # Second database connection
```

> R `keyring` uses the native Windows Credential Vault (`Control Panel > Credential Manager > Windows Credentials`), where you can rotate or delete entries anytime.

---

## 4. Dual-Mode Workflow (`synthetic` vs. `confidential`)

| Mode | Environment Variable | Used By | Data Folder | Live Oracle DB |
| :--- | :--- | :--- | :--- | :--- |
| **Synthetic (Default)** | `FMA_DATA_MODE=synthetic` | AI Agent, CI, Unit Tests, UI Prototyping | `data/synthetic/` | Blocked |
| **Confidential** | `FMA_DATA_MODE=confidential` | **You only**, in external RStudio / Positron / R terminal | `data/confidential/` | Enabled via `keyring` |

### Using in R
```r
library(fmacomp)

# Construct in-memory synthetic data to test MSA Rule-of-Three (>= 3 vessels & >= 3 processors)
synth_df <- data.frame(
  NMFS_AREA    = c(rep(610L, 6), rep(630L, 4)),
  GEAR_TYPE    = c(rep("TRW", 6), rep("HAL", 4)),
  VESSEL_ID    = c("V1", "V2", "V3", "V1", "V2", "V3", "V8", "V9", "V8", "V9"),
  PROCESSOR_ID = c("P1", "P2", "P3", "P1", "P2", "P3", "P8", "P9", "P8", "P9"),
  CATCH_MT     = c(10, 12, 15, 8, 9, 11, 4, 5, 3, 6)
)

safe_table <- fma_screen_summary(
  synth_df,
  group_cols    = c("NMFS_AREA", "GEAR_TYPE"),
  value_cols    = "CATCH_MT",
  vessel_col    = "VESSEL_ID",
  processor_col = "PROCESSOR_ID"
)

# In YOUR OWN external R session when ready to query live Oracle or data/confidential/:
# Sys.setenv(FMA_DATA_MODE = "confidential")
# afsc  <- fma_connect_afsc()
# akfin <- fma_connect_akfin()
```

---

## 5. Active Technical Guardrails in This Folder

- **[GEMINI.md](./GEMINI.md)**: Always-on workspace rules instructing the AI never to ask for credentials, query live databases, or inspect confidential data.
- **[.agents/hooks.json](./.agents/hooks.json) & [security_gate.py](./.agents/hooks/security_gate.py)**: `PreToolUse` hook executed before every AI tool call; hard-denies access to `data/confidential/`, `outputs/confidential/`, `.env*`, `.Renviron`, `.RData`, Oracle wallets, `keyring` reads, env dumps, and `FMA_DATA_MODE=confidential`.
- **[.gitignore](./.gitignore), [.antigravityignore](./.antigravityignore), [.geminiignore](./.geminiignore)**: Excludes confidential paths, data formats (`.rds`, `.parquet`, `.csv`, `.sqlite`), and secrets from both Git and AI indexing.
- **[.githooks/pre-commit](./.githooks/pre-commit) & [git_pre_commit_check.py](./scripts/git_pre_commit_check.py)**: Blocks commits containing confidential directories, restricted data files outside `data/synthetic/`, files > 5 MB, or hardcoded passwords/connection strings.
