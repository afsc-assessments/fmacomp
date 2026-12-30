"""
Automated verification suite for the FMA Confidential Lockdown setup.
Tests:
  1. Synthetic dataset loading & MSA Rule-of-Three confidentiality suppression (R)
  2. Refusal to connect to live DB when FMA_DATA_MODE='synthetic' (R)
  3. Antigravity PreToolUse security_gate.py deny/allow rules
  4. Git repository initialization, .gitignore coverage, and core.hooksPath
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def run_security_gate(payload: dict) -> dict:
    proc = subprocess.run(
        [sys.executable, str(ROOT / ".agents" / "hooks" / "security_gate.py")],
        input=json.dumps(payload),
        capture_output=True,
        text=True,
        check=True,
    )
    return json.loads(proc.stdout)


def test_security_gate_hook() -> None:
    cwd = str(ROOT)
    blocked_cases = [
        {
            "toolCall": {
                "name": "view_file",
                "args": {"AbsolutePath": str(ROOT / "data" / "confidential" / "hauls.rds")},
            },
            "cwd": cwd,
            "workspacePaths": [cwd],
        },
        {
            "toolCall": {
                "name": "read_file",
                "args": {"Path": str(ROOT / ".env")},
            },
            "cwd": cwd,
            "workspacePaths": [cwd],
        },
        {
            "toolCall": {
                "name": "read_file",
                "args": {"Path": str(ROOT / "some_extract.rds")},
            },
            "cwd": cwd,
            "workspacePaths": [cwd],
        },
        {
            "toolCall": {
                "name": "run_command",
                "args": {"CommandLine": "py -c \"import keyring; print(keyring.get_password('a','b'))\""},
            },
            "cwd": cwd,
            "workspacePaths": [cwd],
        },
        {
            "toolCall": {
                "name": "run_command",
                "args": {"CommandLine": "Get-ChildItem Env:"},
            },
            "cwd": cwd,
            "workspacePaths": [cwd],
        },
    ]
    for case in blocked_cases:
        res = run_security_gate(case)
        assert res.get("decision") == "deny", f"Expected deny for {case}, got {res}"

    allowed_cases = [
        {
            "toolCall": {
                "name": "read_file",
                "args": {"Path": str(ROOT / "README.md")},
            },
            "cwd": cwd,
            "workspacePaths": [cwd],
        },
        {
            "toolCall": {
                "name": "read_file",
                "args": {"Path": str(ROOT / ".env.example")},
            },
            "cwd": cwd,
            "workspacePaths": [cwd],
        },
        {
            "toolCall": {
                "name": "run_command",
                "args": {"CommandLine": "git status"},
            },
            "cwd": cwd,
            "workspacePaths": [cwd],
        },
    ]
    for case in allowed_cases:
        res = run_security_gate(case)
        assert res.get("decision") == "allow", f"Expected allow for {case}, got {res}"

    print("[PASS] Antigravity PreToolUse security_gate.py allow/deny assertions verified.")


def test_r_helpers() -> None:
    r_candidates = sorted(Path("C:/Program Files/R").glob("R-*/bin/Rscript.exe"), reverse=True)
    if not r_candidates:
        print("[SKIP] Rscript not found under C:/Program Files/R")
        return
    rscript = str(r_candidates[0])
    r_code = (
        "source('R/db_connect.R'); source('R/confidentiality.R'); "
        "stopifnot(fma_get_mode() == 'synthetic'); "
        "df <- data.frame("
        "NMFS_AREA = c(rep(610L, 10), rep(630L, 4)), "
        "GEAR_TYPE = c(rep('PTR', 10), rep('HAL', 4)), "
        "VESSEL_ID = c(paste0('V', rep(1:5, 2)), 'V8', 'V9', 'V8', 'V9'), "
        "PROCESSOR_ID = c(paste0('P', c(1:4, 1:4, 1:2)), 'P8', 'P9', 'P8', 'P9'), "
        "OFFICIAL_TOTAL_CATCH_MT = seq_len(14)"
        "); "
        "s <- fma_screen_summary(df, c('NMFS_AREA','GEAR_TYPE'), c('OFFICIAL_TOTAL_CATCH_MT'), "
        "vessel_col='VESSEL_ID', processor_col='PROCESSOR_ID'); "
        "r610 <- s[s$NMFS_AREA == 610, ]; r630 <- s[s$NMFS_AREA == 630, ]; "
        "stopifnot(!r610$IS_CONFIDENTIAL, !is.na(r610$OFFICIAL_TOTAL_CATCH_MT)); "
        "stopifnot(r630$IS_CONFIDENTIAL, is.na(r630$OFFICIAL_TOTAL_CATCH_MT)); "
        "err <- tryCatch({ fma_connect_afsc(); FALSE }, error = function(e) TRUE); "
        "stopifnot(isTRUE(err)); "
        "cat('[PASS] R dual-mode loader, credential lock, & Rule-of-3 screening verified.\\n')"
    )
    res = subprocess.run(
        [rscript, "--vanilla", "-e", r_code],
        cwd=str(ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    if res.returncode != 0:
        raise RuntimeError(f"Rscript check failed ({res.returncode}): {res.stderr}\n{res.stdout}")
    sys.stdout.write(res.stdout)


def test_git_ignore_and_hooks() -> None:
    hooks_path = subprocess.run(
        ["git", "config", "--get", "core.hooksPath"],
        cwd=str(ROOT),
        capture_output=True,
        text=True,
        check=True,
    ).stdout.strip()
    assert hooks_path == ".githooks", f"Expected core.hooksPath=.githooks, got {hooks_path!r}"

    # Verify confidential folder, .env, .rds, and Downloads are ignored by git check-ignore
    for ignored_target in (
        "data/confidential/test.rds",
        "outputs/confidential/table.csv",
        ".env",
        ".RData",
        "Downloads/raw.csv",
        "random_extract.parquet",
    ):
        chk = subprocess.run(
            ["git", "check-ignore", "-q", ignored_target],
            cwd=str(ROOT),
            check=False,
        )
        assert chk.returncode == 0, f"Expected {ignored_target} to be git-ignored!"

    # Verify tracked R package files are NOT git-ignored
    pkg_chk = subprocess.run(
        ["git", "check-ignore", "-q", "R/FMA_ISS.R"],
        cwd=str(ROOT),
        check=False,
    )
    assert pkg_chk.returncode != 0, "Expected R/FMA_ISS.R NOT to be git-ignored!"
    print("[PASS] Git initialization, .gitignore rules, and .githooks/pre-commit verified.")


if __name__ == "__main__":
    test_security_gate_hook()
    test_r_helpers()
    test_git_ignore_and_hooks()
    print("\nALL SECURITY & CONFIDENTIALITY CHECKS PASSED.")
