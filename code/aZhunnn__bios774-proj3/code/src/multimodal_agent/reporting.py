"""Small machine-readable and Markdown reporting helpers."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any


def write_run_report(output_dir: str | Path, *, profile: Any, plan: Any, validation: Any, decisions: list[dict[str, Any]] | None = None, run_details: dict[str, Any] | None = None) -> tuple[Path, Path]:
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    details = run_details or {}
    payload = {"profile": profile.to_dict(), "plan": plan.to_dict(), "validation": validation.to_dict(), "decisions": decisions or [], "training_status": details.get("status", "not_implemented"), "run_details": details}
    json_path = output / "agent_run.json"
    json_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    lines = ["# Project 3 Multimodal Agent Run", "", f"Training status: {details.get('status', 'not_implemented')}.", "", "## Dataset profile", "", f"- Modalities: {profile.n_modalities}", f"- Missing expected modalities: {', '.join(profile.missing_modalities) or 'none'}", f"- Pairing: {profile.pairing.pairing_type} ({profile.pairing.shared_count} shared samples)", f"- Characteristics: {', '.join(profile.characteristics)}", "", "## Selected plan", "", f"- Strategy: `{plan.strategy}`", f"- Objective: `{plan.objective}`", f"- Fusion: `{plan.fusion}`", f"- Encoders: {', '.join(f'{key}={value}' for key, value in plan.encoders.items())}", "", "## Validation", "", f"- Valid: `{validation.valid}`"]
    if validation.issues:
        lines.extend(f"- {issue.severity}: {issue.message}" for issue in validation.issues)
    if details:
        lines.extend(["", "## Training and evaluation", "", *[f"- {key}: {value}" for key, value in details.items() if key != "status"], ""])
    bayesian = details.get("bayesian_decision")
    if isinstance(bayesian, dict):
        lines.extend(["", "## Bayesian decision", "", f"- action: {bayesian.get('action')}", f"- candidate: {bayesian.get('candidate_id')}", f"- expected utility: {bayesian.get('expected_utility')}", f"- utility uncertainty: {bayesian.get('utility_uncertainty')}", f"- rationale: {bayesian.get('rationale')}", ""])
    lines.extend(["", "## Decision rationale", "", *[f"- {reason}" for reason in plan.rationale], ""])
    md_path = output / "generated_report.md"
    md_path.write_text("\n".join(lines))
    return json_path, md_path
