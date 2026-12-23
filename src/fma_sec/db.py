"""
Secure FMA Database & Local Extract Loader (Python)
===================================================
Routes automatically between:
  - FMA_DATA_MODE = "synthetic"    -> safe mock data in data/synthetic/ (default)
  - FMA_DATA_MODE = "confidential" -> live Oracle/ODBC or data/confidential/
"""

from __future__ import annotations

import csv
import json
import os
import sqlite3
from dataclasses import dataclass
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parents[2]


@dataclass(frozen=True)
class MaskedCredential:
    """Holds credentials in memory while preventing accidental repr/str printing."""

    username: str
    _password: str

    def __repr__(self) -> str:
        return f"MaskedCredential(username={self.username!r}, password='***REDACTED***')"

    def __str__(self) -> str:
        return self.__repr__()

    def reveal_password(self) -> str:
        return self._password


def get_data_mode() -> str:
    mode = os.environ.get("FMA_DATA_MODE", "synthetic").strip().lower()
    if mode not in ("synthetic", "confidential"):
        raise ValueError(f"Invalid FMA_DATA_MODE={mode!r}. Expected 'synthetic' or 'confidential'.")
    return mode


def require_confidential_mode() -> None:
    if get_data_mode() != "confidential":
        raise PermissionError(
            "Live database/confidential access is blocked while FMA_DATA_MODE='synthetic'. "
            "Set FMA_DATA_MODE=confidential in your own local terminal session outside AI tools."
        )


def get_oracle_credentials(service: str = "fma_oracle_afsc", username: str | None = None) -> MaskedCredential:
    """Retrieve credentials from Windows Credential Manager via `keyring`."""
    require_confidential_mode()
    try:
        import keyring
    except ImportError as exc:
        raise RuntimeError("Install 'keyring' first: py -m pip install keyring") from exc

    resolved_user = username
    if not resolved_user:
        meta_raw = keyring.get_password(f"{service}__meta", "default_user")
        if meta_raw:
            resolved_user = json.loads(meta_raw).get("username")
    if not resolved_user:
        raise RuntimeError(
            f"No username stored for service '{service}'. "
            f"Run `py scripts/setup_credentials.py --service {service}` in your own terminal first."
        )

    pwd = keyring.get_password(service, resolved_user)
    if not pwd:
        raise RuntimeError(
            f"No password found in Windows Credential Manager for '{resolved_user}' under '{service}'."
        )
    return MaskedCredential(username=resolved_user, _password=pwd)


def create_oracle_odbc_connection(dsn: str = "AFSC", service: str = "fma_oracle_afsc", username: str | None = None) -> Any:
    """Open an ODBC connection (via pyodbc) using Windows Credential Manager."""
    require_confidential_mode()
    try:
        import pyodbc
    except ImportError as exc:
        raise RuntimeError("Install 'pyodbc' (or 'oracledb') first: py -m pip install pyodbc") from exc

    cred = get_oracle_credentials(service=service, username=username)
    return pyodbc.connect(f"DSN={dsn};UID={cred.username};PWD={cred.reveal_password()}")


def data_path(filename: str, mode: str | None = None) -> Path:
    active_mode = mode or get_data_mode()
    rel = Path(filename)
    if rel.is_absolute() or ".." in rel.parts:
        raise ValueError("filename must be a relative path inside the data folder.")
    folder = "confidential" if active_mode == "confidential" else "synthetic"
    return PROJECT_ROOT / "data" / folder / rel


def load_extract(filename: str, mode: str | None = None) -> Any:
    """
    Load an extract from data/synthetic/ or data/confidential/.
    Returns a pandas DataFrame if pandas is installed, otherwise list[dict] for CSV
    or sqlite3.Connection for SQLite.
    """
    target = data_path(filename, mode=mode)
    if not target.exists():
        raise FileNotFoundError(f"Extract not found: {target} (mode={mode or get_data_mode()!r})")

    suffix = target.suffix.lower()
    if suffix in (".sqlite", ".sqlite3", ".db"):
        return sqlite3.connect(target)

    try:
        import pandas as pd  # type: ignore
    except ImportError:
        pd = None

    if suffix == ".csv":
        if pd is not None:
            return pd.read_csv(target)
        with target.open("r", newline="", encoding="utf-8") as fh:
            return list(csv.DictReader(fh))

    if suffix == ".parquet":
        if pd is None:
            raise RuntimeError("Install 'pandas' and 'pyarrow' to read .parquet extracts.")
        return pd.read_parquet(target)

    raise ValueError(f"Unsupported file extension '{suffix}'. Use .csv, .parquet, or .sqlite.")
