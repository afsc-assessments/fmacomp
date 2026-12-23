"""
Git Pre-Commit Guard for FMA Confidential Data & Credentials.
Blocks accidental commits of:
  1. Files in confidential/raw/cache directories (even if force-added with `git add -f`)
  2. Data extract formats (.rds, .parquet, .csv, .sqlite, etc.) outside `data/synthetic/`
  3. Environment/session/wallet files (.env, .Renviron, .RData, .Rhistory, cwallet.sso, etc.)
  4. Files larger than 5 MB
  5. Hardcoded passwords, ODBC PWD= strings, SQLAlchemy URLs with passwords, or private keys
"""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path, PurePosixPath

MAX_BYTES = 5 * 1024 * 1024  # 5 MB

BLOCKED_PREFIXES = (
    "data/confidential/",
    "data/raw/",
    "data/cache/",
    "outputs/confidential/",
    "downloads/",
)

BLOCKED_FILENAMES = {
    ".env",
    ".renviron",
    ".rdata",
    ".rhistory",
    ".rprofile.local",
    "cwallet.sso",
    "ewallet.p12",
    "tnsnames.ora",
    "sqlnet.ora",
    "odbc.ini",
}

RESTRICTED_DATA_EXTS = {
    ".rds",
    ".rda",
    ".rdata",
    ".parquet",
    ".feather",
    ".arrow",
    ".sqlite",
    ".sqlite3",
    ".db",
    ".duckdb",
    ".csv",
    ".tsv",
    ".xlsx",
    ".xls",
    ".pkl",
    ".pickle",
    ".sso",
    ".p12",
    ".pfx",
    ".pem",
    ".key",
}

SECRET_LINE_PATTERNS = [
    (
        re.compile(r"-----BEGIN (?:RSA |EC |DSA |OPENSSH )?PRIVATE KEY-----"),
        "Private key block detected",
    ),
    (
        re.compile(r";\s*PWD\s*=\s*(?!\{|\$\{|<|%s)[^;\s'\"&]{3,}", re.IGNORECASE),
        "Hardcoded ODBC ;PWD=... credential in connection string detected",
    ),
    (
        re.compile(r"[a-z0-9+]+://[^/\s:@]+:[^/\s@]{3,}@[^/\s]+", re.IGNORECASE),
        "Database connection URI with embedded password detected",
    ),
    (
        re.compile(
            r"\b(?:db_password|oracle_password|norpac_password|akfin_password|pwd|passwd)\s*(?:<-|=|:)\s*['\"][^'\"]{4,}['\"]",
            re.IGNORECASE,
        ),
        "Hardcoded database password assignment detected",
    ),
    (
        re.compile(r"\b(?:AKIA[0-9A-Z]{16}|ghp_[A-Za-z0-9]{36}|github_pat_[A-Za-z0-9_]{40,})\b"),
        "API / cloud access token detected",
    ),
]


def run_git(args: list[str]) -> str:
    res = subprocess.run(
        ["git", *args],
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        check=False,
    )
    if res.returncode != 0:
        return ""
    return res.stdout


def main() -> int:
    staged_raw = run_git(["diff", "--cached", "--name-only", "--diff-filter=ACMR"])
    staged_files = [line.strip() for line in staged_raw.splitlines() if line.strip()]
    if not staged_files:
        return 0

    violations: list[str] = []

    scannable: set[str] = set()
    for rel in staged_files:
        norm = rel.replace("\\", "/")
        low = norm.lower()
        p = PurePosixPath(low)
        name = p.name

        if any(low.startswith(prefix) for prefix in BLOCKED_PREFIXES):
            violations.append(f"{rel}: located inside a confidential/restricted directory.")
            continue

        if name != ".env.example" and (
            name in BLOCKED_FILENAMES or name.startswith(".env.") or name.startswith(".renviron")
        ):
            violations.append(f"{rel}: secret environment or session file cannot be committed.")
            continue

        if p.suffix in RESTRICTED_DATA_EXTS and not low.startswith("data/synthetic/"):
            violations.append(
                f"{rel}: data/key file ('{p.suffix}') outside 'data/synthetic/' is blocked."
            )
            continue

        disk_path = Path(rel)
        if disk_path.is_file() and disk_path.stat().st_size > MAX_BYTES:
            mb = disk_path.stat().st_size / (1024 * 1024)
            violations.append(f"{rel}: file size ({mb:.1f} MB) exceeds 5 MB safety cap.")
            continue

        # Skip scanning the regex definitions inside security scripts themselves
        if norm not in ("scripts/git_pre_commit_check.py", ".agents/hooks/security_gate.py"):
            scannable.add(norm)

    if scannable:
        diff_text = run_git(["diff", "--cached", "-U0"])
        current_file: str | None = None
        line_in_diff = 0
        for line in diff_text.splitlines():
            if line.startswith("+++ b/"):
                cand = line[6:].strip()
                current_file = cand if cand in scannable else None
                line_in_diff = 0
                continue
            if current_file is None:
                continue
            line_in_diff += 1
            if line.startswith("+"):
                added = line[1:]
                for pattern, msg in SECRET_LINE_PATTERNS:
                    if pattern.search(added):
                        violations.append(f"{current_file} (diff line {line_in_diff}): {msg}.")

    if violations:
        sys.stderr.write("\n====================================================================\n")
        sys.stderr.write("COMMIT BLOCKED BY FMA CONFIDENTIALITY & SECRET GUARD\n")
        sys.stderr.write("====================================================================\n")
        for v in violations:
            sys.stderr.write(f"  [X] {v}\n")
        sys.stderr.write("\nUnstage with `git reset HEAD <file>` and remove any secrets/data.\n")
        sys.stderr.write("====================================================================\n\n")
        return 1

    return 0


if __name__ == "__main__":
    sys.exit(main())
