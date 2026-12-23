"""
Antigravity PreToolUse Security Gate for FMA Observer Data & Credentials.
Blocks AI agent tool calls from reading confidential data zones, local secrets,
session dumps, or executing live credential/database commands.
"""

from __future__ import annotations

import json
import os
import re
import sys
from pathlib import PurePath

BLOCKED_DIR_SEGMENTS = {
    "confidential",  # covers data/confidential and outputs/confidential
}

BLOCKED_REL_PREFIXES = (
    "data/confidential",
    "data/raw",
    "data/cache",
    "outputs/confidential",
    "downloads",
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
    ".pgpass",
    ".netrc",
}

DATA_EXTENSIONS = {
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
    ".pkl",
    ".pickle",
    ".sso",
    ".p12",
    ".pfx",
    ".pem",
    ".key",
}

# Shell command patterns blocked when invoked by the AI agent via run_command
BLOCKED_CMD_PATTERNS = [
    (
        re.compile(r"(data|outputs)[/\\]confidential", re.IGNORECASE),
        "Access to confidential data/output directories is blocked for the AI agent.",
    ),
    (
        re.compile(r"data[/\\](raw|cache)", re.IGNORECASE),
        "Access to data/raw and data/cache is blocked for the AI agent.",
    ),
    (
        re.compile(r"FMA_DATA_MODE\s*=\s*['\"]?confidential", re.IGNORECASE),
        "Agent commands must run in FMA_DATA_MODE=synthetic, never confidential.",
    ),
    (
        re.compile(
            r"(keyring::key_get|keyring\.get_password|keyring\s+get|cmdkey\s+/list|VaultCmd|Get-StoredCredential)",
            re.IGNORECASE,
        ),
        "Reading OS Credential Manager / keyring secrets from agent shell commands is blocked.",
    ),
    (
        re.compile(
            r"(Get-ChildItem\s+Env:|gci\s+env:|dir\s+env:|printenv|\bset\s*$)",
            re.IGNORECASE,
        ),
        "Wholesale environment variable dumps are blocked to prevent secret leakage.",
    ),
    (
        re.compile(r"(?<![\w.])\.env(?!\.example\b)(\.[\w-]+)?\b", re.IGNORECASE),
        "Reading .env files from agent shell commands is blocked.",
    ),
    (
        re.compile(r"(\.Renviron|\.RData|\.Rhistory|cwallet\.sso|ewallet\.p12)", re.IGNORECASE),
        "Reading R session dumps, .Renviron, or Oracle wallets is blocked.",
    ),
    (
        re.compile(r"\b(sqlplus)\b", re.IGNORECASE),
        "Direct live Oracle CLI sessions from agent commands are blocked.",
    ),
]


def deny(reason: str) -> None:
    json.dump({"decision": "deny", "reason": f"[FMA Security Gate] {reason}"}, sys.stdout)
    sys.stdout.write("\n")
    sys.exit(0)


def allow() -> None:
    json.dump({"decision": "allow"}, sys.stdout)
    sys.stdout.write("\n")
    sys.exit(0)


def normalize_rel(target_path: str, cwd: str, workspace_paths: list[str]) -> str:
    norm = os.path.normpath(target_path).replace("\\", "/")
    roots = [os.path.normpath(p).replace("\\", "/") for p in ([cwd] + workspace_paths) if p]
    for root in roots:
        if norm.lower().startswith(root.lower().rstrip("/") + "/"):
            return norm[len(root.rstrip("/")) + 1 :]
        if norm.lower() == root.lower().rstrip("/"):
            return ""
    return norm


def check_path_arg(path_str: str, cwd: str, workspace_paths: list[str]) -> str | None:
    if not path_str:
        return None
    rel = normalize_rel(path_str, cwd, workspace_paths)
    rel_lower = rel.lower()
    while rel_lower.startswith("./"):
        rel_lower = rel_lower[2:]
    p = PurePath(rel_lower)
    name = p.name

    # Allow .env.example explicitly
    if name == ".env.example":
        return None

    # Block .env and .env.* variants
    if name == ".env" or name.startswith(".env.") or name.startswith(".renviron"):
        return f"Access to secret environment file '{name}' is prohibited."

    if name in BLOCKED_FILENAMES:
        return f"Access to protected credential/session file '{name}' is prohibited."

    for prefix in BLOCKED_REL_PREFIXES:
        if rel_lower == prefix or rel_lower.startswith(prefix + "/"):
            return f"Access to protected confidential directory '{prefix}/' is prohibited."

    if any(seg in BLOCKED_DIR_SEGMENTS for seg in p.parts):
        return f"Access to confidential path '{rel}' is prohibited."

    # Block binary/extract data formats unless inside data/synthetic/
    suffix = p.suffix.lower()
    if suffix in DATA_EXTENSIONS:
        if not rel_lower.startswith("data/synthetic/"):
            return (
                f"Access to data/key file '{rel}' ({suffix}) outside 'data/synthetic/' "
                "is prohibited to protect FMA observer confidentiality."
            )

    # Block non-workspace sensitive OS credential locations
    raw_lower = path_str.replace("\\", "/").lower()
    for sensitive in ("/.ssh/", "/.aws/", "/microsoft/credentials", "/microsoft/vault"):
        if sensitive in raw_lower:
            return f"Access to host credential path '{path_str}' is prohibited."

    return None


def main() -> None:
    try:
        payload = json.load(sys.stdin)
    except Exception:
        allow()
        return

    tool_call = payload.get("toolCall") or {}
    args = tool_call.get("args") or {}
    cwd = payload.get("cwd") or ""
    workspace_paths = payload.get("workspacePaths") or []

    path_keys = {
        "path",
        "absolutepath",
        "targetfile",
        "directory",
        " directorypath",
        "directorypath",
        "searchpath",
        "searchdirectory",
        "file",
        "filepath",
    }
    cmd_keys = {"commandline", "command"}

    def walk_args(obj: object) -> None:
        if isinstance(obj, dict):
            for k, v in obj.items():
                kl = k.lower()
                if kl in path_keys:
                    if isinstance(v, str):
                        err = check_path_arg(v, cwd, workspace_paths)
                        if err:
                            deny(err)
                    elif isinstance(v, list):
                        for item in v:
                            if isinstance(item, str):
                                err = check_path_arg(item, cwd, workspace_paths)
                                if err:
                                    deny(err)
                elif kl in cmd_keys and isinstance(v, str):
                    for regex, reason in BLOCKED_CMD_PATTERNS:
                        if regex.search(v):
                            deny(reason)
                else:
                    walk_args(v)
        elif isinstance(obj, list):
            for item in obj:
                walk_args(item)

    walk_args(args)
    allow()


if __name__ == "__main__":
    main()
