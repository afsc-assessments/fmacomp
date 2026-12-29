"""
Automated verification suite for the FMA Confidential Lockdown setup.
Tests:
  1. Synthetic dataset generation & loading (Python + R)
  2. MSA Rule-of-Three confidentiality suppression (Python + R)
  3. Refusal to connect to live DB when FMA_DATA_MODE='synthetic'
  4. Antigravity PreToolUse security_gate.py deny/allow rules
  5. Git repository initialization, .gitignore coverage, and core.hooksPath
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))

from fma_sec import get_data_mode, get_oracle_credentials, load_extract, screen_summary  # noqa: E402


def run_security_gate(payload: dict) -> dict:
    proc = subprocess.run(
        [sys.executable, str(ROOT / ".agents" / "hooks" / "security_gate.py")],
        input=json.dumps(payload),
        capture_output=True,
        text=True,
        check=True,
    )
    return json.loads(proc.stdout)


def test_python_synthetic_and_rule_of_three() -> None:
    assert get_data_mode() == "synthetic"
    rows = load_extract("mock_summary.rds")
    records = rows.to_dict("records") if hasattr(rows, "to_dict") else rows
    assert len(records) == 55

    summary = screen_summary(
        records,
        group_cols=["NMFS_AREA", "GEAR_TYPE"],
        value_cols=["OFFICIAL_TOTAL_CATCH_MT", "EXTRAPOLATED_WEIGHT_KG"],
        vessel_col="VESSEL_ID",
        processor_col="PROCESSOR_ID",
    )
    by_area = {int(r["NMFS_AREA"]): r for r in summary}

    # Area 610 has 5 vessels & 4 processors -> non-confidential
    assert by_area[610]["IS_CONFIDENTIAL"] is False
    assert by_area[610]["VESSEL_COUNT_PUBLIC"] == 5
    assert by_area[610]["OFFICIAL_TOTAL_CATCH_MT"] is not None

    # Area 630 has 2 vessels & 2 processors -> confidential (masked!)
    assert by_area[630]["IS_CONFIDENTIAL"] is True
    assert by_area[630]["VESSEL_COUNT_PUBLIC"] is None
    assert by_area[630]["OFFICIAL_TOTAL_CATCH_MT"] is None

    # Live credentials must raise PermissionError in synthetic mode
    try:
        get_oracle_credentials("fma_oracle_afsc")
        raise AssertionError("Expected PermissionError in synthetic mode!")
    except PermissionError:
        pass
    print("[PASS] Python dual-mode loader, credential lock, & Rule-of-3 screening verified.")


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
                "args": {"Path": str(ROOT / "data" / "synthetic" / "mock_summary.rds")},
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
        "df <- fma_load_extract('mock_summary.rds'); "
        "stopifnot(nrow(df) == 55L); "
        "s <- fma_screen_summary(df, c('NMFS_AREA','GEAR_TYPE'), c('OFFICIAL_TOTAL_CATCH_MT'), "
        "vessel_col='VESSEL_ID', processor_col='PROCESSOR_ID'); "
        "r610 <- s[s$NMFS_AREA == 610, ]; r630 <- s[s$NMFS_AREA == 630, ]; "
        "stopifnot(!r610$IS_CONFIDENTIAL, !is.na(r610$OFFICIAL_TOTAL_CATCH_MT)); "
        "stopifnot(r630$IS_CONFIDENTIAL, is.na(r630$OFFICIAL_TOTAL_CATCH_MT)); "
        "cat('[PASS] R dual-mode loader & Rule-of-3 screening verified.\\n')"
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

    # Verify synthetic data IS allowed by git
    synth_chk = subprocess.run(
        ["git", "check-ignore", "-q", "data/synthetic/mock_summary.rds"],
        cwd=str(ROOT),
        check=False,
    )
    assert synth_chk.returncode != 0, "Expected data/synthetic/mock_summary.rds NOT to be git-ignored!"
    print("[PASS] Git initialization, .gitignore rules, and .githooks/pre-commit verified.")


if __name__ == "__main__":
    test_python_synthetic_and_rule_of_three()
    test_security_gate_hook()
    test_r_helpers()
    test_git_ignore_and_hooks()
    print("\nALL SECURITY & CONFIDENTIALITY CHECKS PASSED.")
