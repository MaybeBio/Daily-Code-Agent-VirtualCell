"""Paths and per-model settings.

Every model notebook calls ``load_settings(<model folder>)`` first. It reads, in order
(later files win):

1. ``code/.env``                   shared settings (optional)
2. ``code/models/<model>/.env``    model-specific settings (``code/Tasks/.env`` for the tasks)
3. ``code/.env.local``             this machine's own overrides, e.g. data folders kept
                                   elsewhere (optional, not part of the submission)

Values already set in the real environment are never overwritten, so you can
override anything for a single run with e.g. ``$env:BATCH_SIZE=4`` in PowerShell.
Relative paths in these files are taken relative to the ``code/`` folder.
"""
from __future__ import annotations

import os
import re
from pathlib import Path

CODE_DIR = Path(__file__).resolve().parents[2]   # the code/ folder: everything the code needs lives in it
MODELS_DIR = CODE_DIR / "models"


def _parse_env_file(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    if not path.is_file():
        return out
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, val = line.split("=", 1)
        key = key.strip()
        if key.startswith("export "):
            key = key[len("export "):].strip()
        val = val.strip()
        if " #" in val and not val.startswith(("'", '"')):
            val = val.split(" #", 1)[0].rstrip()
        if len(val) >= 2 and val[0] == val[-1] and val[0] in "'\"":
            val = val[1:-1]
        out[key] = os.path.expandvars(os.path.expanduser(val))
    return out


def load_settings(model: str | None = None) -> dict[str, str]:
    """Load .env files into ``os.environ`` (without overriding) and return the merged view."""
    merged: dict[str, str] = {}
    merged.update(_parse_env_file(CODE_DIR / ".env"))
    if model is not None:
        folder = CODE_DIR / "Tasks" if model == "tasks" else MODELS_DIR / model
        merged.update(_parse_env_file(folder / ".env"))
    merged.update(_parse_env_file(CODE_DIR / ".env.local"))
    for k, v in merged.items():
        os.environ.setdefault(k, v)
    return {k: os.environ[k] for k in merged}


def env(key: str, default: str | None = None) -> str | None:
    return os.environ.get(key, default)


def env_int(key: str, default: int) -> int:
    v = os.environ.get(key)
    return int(v) if v not in (None, "") else default


def env_bool(key: str, default: bool = False) -> bool:
    v = os.environ.get(key)
    if v in (None, ""):
        return default
    return v.strip().lower() in {"1", "true", "yes", "y", "on"}


def env_list(key: str, default: list[str]) -> list[str]:
    v = os.environ.get(key)
    if v in (None, ""):
        return list(default)
    return [x.strip() for x in v.split(",") if x.strip()]


def _wsl_path(s: str) -> str:
    """On Linux/WSL, turn a Windows path like C:/Users/x or C:\\Users\\x into /mnt/c/Users/x,
    so the same .env works for the Windows notebooks and for Tahoe-X1 in WSL."""
    m = re.match(r"^([A-Za-z]):[\\/](.*)$", s)
    if os.name != "nt" and m:
        return f"/mnt/{m.group(1).lower()}/" + m.group(2).replace("\\", "/")
    return s


def _path(key: str, default: Path) -> Path:
    """Path from the environment; relative paths are taken relative to the code/ folder
    (notebooks run with their own folder as working directory)."""
    p = Path(_wsl_path(os.path.expanduser(env(key, str(default)))))
    return p if p.is_absolute() else (CODE_DIR / p).resolve()


def data_dir() -> Path:
    """Raw datasets + gene reference tables (large; can live elsewhere)."""
    return _path("CGBENCH_DATA_DIR", CODE_DIR / "data")


def subsets_dir() -> Path:
    """The fixed cell subsets are small and part of the experiment design: always in code/data/."""
    return CODE_DIR / "data" / "subsets"


def embeddings_dir() -> Path:
    return _path("CGBENCH_EMBEDDINGS_DIR", CODE_DIR / "Embeddings")


def cache_dir() -> Path:
    """Model checkpoints and other large downloads. Kept outside OneDrive by default."""
    p = _path("CGBENCH_CACHE_DIR", Path.home() / ".cgbench" / "cache")
    p.mkdir(parents=True, exist_ok=True)
    return p
