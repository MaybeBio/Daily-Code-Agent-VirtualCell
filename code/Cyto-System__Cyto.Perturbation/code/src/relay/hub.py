"""Hugging Face Hub helper for downloading verified RELAY checkpoints."""

from __future__ import annotations

from pathlib import Path
from typing import Literal

DEFAULT_HF_REPO = "KassdinZheng/Cyto.Perturbation"
CHECKPOINT_SUBDIRS: dict[str, str] = {
    "perturbqa": "perturbqa-samecell-v1",
    "perturbqa-samecell-v1": "perturbqa-samecell-v1",
    "genetak": "genetak-compounds-v1",
    "genetak-compounds-v1": "genetak-compounds-v1",
}

CheckpointName = Literal[
    "perturbqa",
    "perturbqa-samecell-v1",
    "genetak",
    "genetak-compounds-v1",
]


def resolve_checkpoint_subdir(checkpoint: str) -> str:
    key = checkpoint.strip().lower()
    if key not in CHECKPOINT_SUBDIRS:
        allowed = ", ".join(sorted(CHECKPOINT_SUBDIRS))
        raise ValueError(f"Unknown checkpoint {checkpoint!r}; expected one of: {allowed}")
    return CHECKPOINT_SUBDIRS[key]


def download_checkpoint(
    checkpoint: CheckpointName = "perturbqa-samecell-v1",
    *,
    repo_id: str = DEFAULT_HF_REPO,
    local_dir: str | Path | None = None,
    cache_dir: str | Path | None = None,
    revision: str | None = None,
    token: str | bool | None = None,
    verify_sha256: bool = True,
) -> Path:
    """Download a RELAY checkpoint subdirectory from Hugging Face Hub and verify SHA-256.

    Args:
        checkpoint: Either ``"perturbqa-samecell-v1"`` (alias ``"perturbqa"``) or
            ``"genetak-compounds-v1"`` (alias ``"genetak"``).
        repo_id: Hugging Face model repository id (default: ``KassdinZheng/Cyto.Perturbation``).
        local_dir: Optional directory to materialize files into.
        cache_dir: Optional Hugging Face cache directory.
        revision: Optional Git revision / commit SHA / tag on the Hub.
        token: Optional Hugging Face access token (needed if the repo is private).
        verify_sha256: Verify every file listed in ``manifest.json`` after download.

    Returns:
        Resolved local ``Path`` to the checkpoint directory containing ``manifest.json``.
    """
    try:
        from huggingface_hub import snapshot_download
    except ImportError as exc:
        raise ImportError(
            "Downloading checkpoints from Hugging Face Hub requires `huggingface_hub`. "
            "Install it with: pip install 'relay-perturb[hub]' (or `pip install huggingface_hub`)."
        ) from exc

    subdir = resolve_checkpoint_subdir(checkpoint)
    snapshot_root = Path(
        snapshot_download(
            repo_id=repo_id,
            allow_patterns=[f"{subdir}/*", "MODEL_LICENSE.md"],
            local_dir=str(local_dir) if local_dir is not None else None,
            cache_dir=str(cache_dir) if cache_dir is not None else None,
            revision=revision,
            token=token,
        )
    )
    checkpoint_dir = (snapshot_root / subdir).resolve()
    if not (checkpoint_dir / "manifest.json").is_file():
        raise FileNotFoundError(
            f"Expected manifest.json inside downloaded checkpoint directory: {checkpoint_dir}"
        )
    if verify_sha256:
        from .engine import verify_manifest

        verify_manifest(checkpoint_dir)
    return checkpoint_dir
