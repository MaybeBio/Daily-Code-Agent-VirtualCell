"""Configuration management and language prompt construction for POMA."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG_PATH = REPO_ROOT / "configs" / "poma_benchmark.yaml"
DATA_DIR = REPO_ROOT / "data"
RAW_DATA_DIR = DATA_DIR / "raw"
PROCESSED_DATA_DIR = DATA_DIR / "processed"
EMBEDDINGS_DIR = DATA_DIR / "embeddings"
RESULTS_DIR = REPO_ROOT / "results"
CHECKPOINTS_DIR = REPO_ROOT / "checkpoints"


def load_config(config_path: Path | str = DEFAULT_CONFIG_PATH) -> dict[str, Any]:
    """Load the master POMA benchmark YAML configuration."""
    path = Path(config_path)
    with path.open("r", encoding="utf-8") as fh:
        return yaml.safe_load(fh)


@dataclass(frozen=True)
class PropertyPromptSpec:
    """Structured metadata defining a biological coordinate for language conditioning."""

    endpoint_id: str
    display_name: str
    domain: str  # "small_molecule" or "antibody"
    category: str
    task_type: str  # "regression" or "binary"
    units: str
    normalization: str
    direction: str
    description: str


def build_property_prompt(
    spec: PropertyPromptSpec,
    mode: str = "standard",
    corrupted_spec: PropertyPromptSpec | None = None,
) -> str:
    """Construct a natural-language coordinate prompt for POMA conditioning.

    Supported modes for controlled prompt/unit/corruption ablations:
    - 'standard': Full semantic description, units, normalization, and JSON output schema.
    - 'paraphrased': Semantically equivalent free-form clinical/biophysical wording.
    - 'templated_minimal': Minimal key-value identifier without domain prose.
    - 'unit_rescaled': Prompt reflects a 1000x unit rescale (e.g. shifted log scale).
    - 'direction_flipped': Perturbs desirable directionality metadata.
    - 'endpoint_corrupted': Replaces prompt semantics with a mismatched endpoint.
    """
    active = corrupted_spec if (mode == "endpoint_corrupted" and corrupted_spec is not None) else spec
    schema_hint = (
        '{"mean": float, "std": float}'
        if active.task_type == "regression"
        else '{"prob_positive": float}'
    )

    if mode == "templated_minimal":
        return (
            f"Domain={active.domain} | Property={active.endpoint_id} | "
            f"Type={active.task_type} | Scale={active.normalization} | Schema={schema_hint}"
        )

    if mode == "paraphrased":
        return (
            f"Evaluate the {active.domain.replace('_', ' ')} candidate for {active.display_name} "
            f"({active.category}). Assay context: {active.description} "
            f"Measurements are reported in {active.units} and standardized via {active.normalization} "
            f"(optimization preference: {active.direction}). Predict calibrated output parameters {schema_hint}."
        )

    units_str = active.units
    norm_str = active.normalization
    direction_str = active.direction

    if mode == "unit_rescaled":
        units_str = f"10^3 x ({active.units})"
        norm_str = f"{active.normalization} [shifted +3.0 log10 / 1000x unit factor]"
    elif mode == "direction_flipped":
        flip_map = {
            "higher_favorable": "lower_favorable",
            "lower_favorable": "higher_favorable",
            "lower_moderate_favorable": "higher_favorable",
        }
        direction_str = flip_map.get(active.direction, "inverted_preference")

    return (
        f"[Task] Score {active.domain.replace('_', ' ')} property: {active.display_name} "
        f"(Category: {active.category}; Type: {active.task_type}).\n"
        f"[Assay & Mechanism] {active.description}\n"
        f"[Coordinate System] Units: {units_str} | Normalization: {norm_str} | "
        f"Desirable direction: {direction_str}.\n"
        f"[Output Distribution] Parameterize {schema_hint} in normalized coordinate space."
    )
