"""Project-local path registry and cache isolation (keeps all caches inside workspace)."""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class ProjectPaths:
    root: Path
    data_raw: Path
    data_processed: Path
    data_demo: Path
    checkpoints: Path
    outputs_runs: Path
    outputs_summary: Path
    outputs_figures: Path
    cache_dir: Path


def get_project_root() -> Path:
    env_root = os.environ.get("SCBRIDGE_ROOT")
    if env_root:
        return Path(env_root).resolve()
    # src/scbridge_fm/paths.py -> project root is two levels up from src
    return Path(__file__).resolve().parents[2]


def get_paths(create: bool = True) -> ProjectPaths:
    root = get_project_root()
    paths = ProjectPaths(
        root=root,
        data_raw=root / "data" / "raw",
        data_processed=root / "data" / "processed",
        data_demo=root / "data" / "demo",
        checkpoints=root / "checkpoints",
        outputs_runs=root / "outputs" / "runs",
        outputs_summary=root / "outputs" / "summary",
        outputs_figures=root / "outputs" / "figures",
        cache_dir=root / ".cache",
    )
    if create:
        for p in (
            paths.data_raw,
            paths.data_processed,
            paths.data_demo,
            paths.checkpoints,
            paths.outputs_runs,
            paths.outputs_summary,
            paths.outputs_figures,
            paths.cache_dir,
            paths.cache_dir / "torch",
            paths.cache_dir / "matplotlib",
            paths.cache_dir / "numba",
            paths.cache_dir / "scanpy",
            paths.cache_dir / "hf",
        ):
            p.mkdir(parents=True, exist_ok=True)
    return paths


def configure_local_caches() -> ProjectPaths:
    """Redirect Torch / Numba / Matplotlib / HuggingFace caches into project .cache."""
    os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")
    os.environ.setdefault("PYTORCH_ENABLE_MPS_FALLBACK", "1")
    os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
    paths = get_paths(create=True)
    os.environ.setdefault("TORCH_HOME", str(paths.cache_dir / "torch"))
    os.environ.setdefault("MPLCONFIGDIR", str(paths.cache_dir / "matplotlib"))
    os.environ.setdefault("NUMBA_CACHE_DIR", str(paths.cache_dir / "numba"))
    os.environ.setdefault("HF_HOME", str(paths.cache_dir / "hf"))
    os.environ.setdefault("XDG_CACHE_HOME", str(paths.cache_dir))
    return paths
