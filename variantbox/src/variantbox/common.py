"""Small shared utilities; no private-data imports."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

VERSION = "landscape-v1"
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"


def canonical(value) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def digest(value) -> str:
    return hashlib.sha256(canonical(value).encode()).hexdigest()


def file_hash(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def urn_cache_path(raw: Path, urn: str, suffix: str) -> Path:
    """Return a cross-platform cache path for a MaveDB URN.

    Windows NTFS forbids ':' in filenames (one colon writes a hidden Alternate Data
    Stream; two colons raise OSError Errno 22). Sanitize ':' to '_' by default, while
    still reading an existing colon-named file on POSIX caches if present.
    """
    import os

    safe = raw / f"{urn.replace(':', '_')}.{suffix}"
    if os.name != "nt" and ":" in urn:
        legacy = raw / f"{urn}.{suffix}"
        if legacy.exists():
            return legacy
    return safe


def write_json(path: Path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def manifest(public: Path) -> dict:
    data = json.loads((public / "manifest.json").read_text())
    if data.get("schema") != VERSION:
        raise ValueError("unsupported landscape bundle")
    for name, expected in data["files"].items():
        if Path(name).name != name or file_hash(public / name) != expected:
            raise ValueError("public bundle checksum mismatch")
    return data
