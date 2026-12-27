"""Unit tests for scripts/export_space_validations.py."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path
from types import ModuleType

ROOT = Path(__file__).resolve().parents[2]


def _load_script() -> ModuleType:
    path = ROOT / "scripts" / "export_space_validations.py"
    spec = importlib.util.spec_from_file_location("export_space_validations", path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_export_space_validations_round_trips_strict_json() -> None:
    mod = _load_script()
    payload = mod.build(root=ROOT)
    raw = mod.serialize(payload)
    parsed = json.loads(raw.decode("utf-8"))
    assert parsed == payload
    assert parsed["seals"]["verified"] == 34
    assert parsed["seals"]["total"] == 34
    assert parsed["mechanisms"]["total"] == 6
    assert len(parsed["biomarker_and_perturbation_audits"]) == 23
    assert parsed["outcome4_safety_audit"]["n_trials_with_posted_ae"] == 30
