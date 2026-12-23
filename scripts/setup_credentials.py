"""
Interactive One-Time Credential Setup (Python)
==============================================
IMPORTANT: Run this script YOURSELF in your own Windows PowerShell / Command Prompt
window — NEVER run it through the AI chat or paste passwords into chat.

Usage (in external terminal):
    py scripts/setup_credentials.py --service fma_oracle_afsc
    py scripts/setup_credentials.py --service fma_oracle_akfin

Requires:
    py -m pip install keyring
"""

from __future__ import annotations

import argparse
import getpass
import json
import sys


def main() -> None:
    try:
        import keyring
    except ImportError:
        print("ERROR: Python 'keyring' package is not installed.", file=sys.stderr)
        print("Install it first with: py -m pip install keyring", file=sys.stderr)
        sys.exit(1)

    parser = argparse.ArgumentParser(
        description="Store FMA database credentials securely in Windows Credential Manager."
    )
    parser.add_argument(
        "--service",
        default="fma_oracle_afsc",
        help="Credential service key (default: fma_oracle_afsc; e.g., fma_oracle_akfin)",
    )
    args = parser.parse_args()

    print(f"\n--- Configuring Windows Credential Manager entry: '{args.service}' ---")
    username = input("Database Username: ").strip()
    if not username:
        print("ERROR: Username cannot be empty.", file=sys.stderr)
        sys.exit(1)

    password = getpass.getpass(f"Database Password for '{username}' (input hidden): ")
    if not password:
        print("ERROR: Password cannot be empty.", file=sys.stderr)
        sys.exit(1)

    # Store both the password (keyed by username) and a non-secret default username pointer
    keyring.set_password(args.service, username, password)
    keyring.set_password(f"{args.service}__meta", "default_user", json.dumps({"username": username}))

    # Clear local variable reference immediately
    del password
    print(f"[OK] Stored password for '{username}' in Windows Credential Manager under '{args.service}'.")


if __name__ == "__main__":
    main()
