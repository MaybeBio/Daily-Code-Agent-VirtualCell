"""Load verified reference tumor controls and mean_delta_global from google/cellgemma-e4b."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
from huggingface_hub import hf_hub_download


def load_hf_json(model_id: str, filename: str, cache_dir: Path | None = None) -> dict[str, Any]:
    """Download and parse a JSON artifact from the CellGemma Hugging Face repository."""
    kwargs: dict[str, Any] = {}
    if cache_dir is not None:
        kwargs["cache_dir"] = str(cache_dir)
    local_path = hf_hub_download(repo_id=model_id, filename=filename, **kwargs)
    with open(local_path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def load_mean_deltas(
    model_id: str = "google/cellgemma-e4b",
    decoder_name: str = "tahoe",
    cache_dir: Path | None = None,
) -> dict[str, float]:
    """Load the official mean_delta_global.json vector for a given CellGemma decoder."""
    raw = load_hf_json(model_id, f"decoders/{decoder_name}/mean_delta_global.json", cache_dir)
    return {k.upper(): float(v) for k, v in raw.items()}


def extract_tumor_control_profiles(
    model_id: str = "google/cellgemma-e4b",
    datasets: list[str] | None = None,
    max_cells_per_dataset: int = 5,
    cache_dir: Path | None = None,
) -> list[dict[str, Any]]:
    """Extract reference cancer/TME baseline cells directly from CellGemma's controls_sample.json."""
    target_datasets = datasets or ["tahoe", "emeraldbay", "tisch"]
    controls_all = load_hf_json(model_id, "controls_sample.json", cache_dir=cache_dir)

    profiles: list[dict[str, Any]] = []
    for ds_name in target_datasets:
        if ds_name not in controls_all:
            continue
        ds_block = controls_all[ds_name]
        genes = [g.upper() for g in ds_block["genes"]]
        cells = ds_block.get("cells", [])[:max_cells_per_dataset]
        mean_deltas = load_mean_deltas(model_id, ds_name, cache_dir=cache_dir)

        for idx, cell in enumerate(cells):
            expr = np.asarray(cell["expression"], dtype=np.float32)
            meta = {k: v for k, v in cell.items() if k != "expression"}
            profiles.append(
                {
                    "profile_id": f"tumor_{ds_name}_{idx}",
                    "compartment": "tumor",
                    "source_dataset": ds_name,
                    "cell_idx": idx,
                    "metadata": meta,
                    "genes": genes,
                    "expression": expr,
                    "mean_deltas": mean_deltas,
                }
            )
    return profiles
