"""Download lightweight CellGemma helper assets and ExpressionDecoders (~10 MB)."""

from __future__ import annotations

import shutil
from pathlib import Path

from huggingface_hub import hf_hub_download

from cellgemma_core import MODEL_ID

ROOT = Path(__file__).resolve().parent.parent
ASSETS_DIR = ROOT / "data" / "cellgemma_assets"
DECODERS_NEEDED = ["tahoe", "parse", "k562"]


def download_assets() -> None:
    """Download controls_sample.json, kg_sentences.json, and required ExpressionDecoders."""
    ASSETS_DIR.mkdir(parents=True, exist_ok=True)
    for fname in ["controls_sample.json", "kg_sentences.json"]:
        target = ASSETS_DIR / fname
        if not target.exists():
            cached = hf_hub_download(MODEL_ID, fname)
            shutil.copy2(cached, target)
            print(f"[assets] Downloaded {fname} -> {target}")
        else:
            print(f"[assets] Already present: {target}")

    for dec in DECODERS_NEEDED:
        dec_dir = ASSETS_DIR / "decoders" / dec
        dec_dir.mkdir(parents=True, exist_ok=True)
        for fname in ["config.json", "mean_delta_global.json", "model.safetensors"]:
            target = dec_dir / fname
            if not target.exists():
                cached = hf_hub_download(MODEL_ID, f"decoders/{dec}/{fname}")
                shutil.copy2(cached, target)
        print(f"[assets] Ready decoder: {dec}")


if __name__ == "__main__":
    download_assets()
    print("[done] All CellGemma assets ready.")
