"""Config loading. Paths are resolved relative to the project root (cwd by default)."""
from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml


@dataclass
class Config:
    raw: dict[str, Any]
    root: Path
    source_path: Path

    def __getitem__(self, key: str) -> Any:
        return self.raw[key]

    def get(self, key: str, default: Any = None) -> Any:
        return self.raw.get(key, default)

    def path(self, name: str) -> Path:
        return (self.root / self.raw["paths"][name]).resolve()

    @property
    def dataset_id(self) -> str:
        return self.raw["dataset_id"]

    @property
    def assays(self) -> list[str]:
        return list(self.raw["assays"])

    @property
    def is_fixture(self) -> bool:
        return self.raw.get("mode") == "fixture"

    def hash(self) -> str:
        return hashlib.sha256(json.dumps(self.raw, sort_keys=True).encode()).hexdigest()[:16]


def load_config(path: str | Path, root: str | Path | None = None) -> Config:
    p = Path(path)
    raw = yaml.safe_load(p.read_text())
    r = Path(root) if root else Path.cwd()
    return Config(raw=raw, root=r.resolve(), source_path=p.resolve())


def load_dotenv(root: Path) -> None:
    """Minimal .env reader (KEY=VALUE lines). Never logs values."""
    import os

    env = root / ".env"
    if not env.exists():
        return
    for line in env.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        k, v = line.split("=", 1)
        os.environ.setdefault(k.strip(), v.strip())
