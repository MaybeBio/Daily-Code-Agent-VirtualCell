#!/usr/bin/env python3
"""Run deterministic CT.gov safety audit for Outcome 4 (Safety & Access).

Reads ``data/vitiligo.db`` and writes ``docs/safety-access/data/trial-safety-audit.json``.

Usage:
    python scripts/safety/audit_safety_events.py
"""

from __future__ import annotations

import json
from pathlib import Path

from vitiligo.reports.safety_audit import audit_vitiligo_safety_db

ROOT = Path(__file__).resolve().parent.parent.parent
DB_PATH = ROOT / "data" / "vitiligo.db"
OUT_PATH = ROOT / "docs" / "safety-access" / "data" / "trial-safety-audit.json"


def main() -> None:
    report = audit_vitiligo_safety_db(DB_PATH)
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    print(
        f"Audited {report['n_vitiligo_trials_with_posted_ae']} CT.gov vitiligo trials "
        f"({report['n_targeted_immunomodulator_trials']} targeted immunomodulator trials) -> "
        f"{OUT_PATH.relative_to(ROOT)}"
    )
    print("\nPooled SAE & Mortality Summary (deduplicated; Total rows excluded):")
    for row in report["pooled_summary"]:
        print(
            f"  {row['modality']:18s} | {row['exposure_period']:25s} | {row['arm_role']:7s} | "
            f"trials={row['n_trials']:2d} arms={row['n_arms']:2d} | "
            f"SAE={row['sae_affected']:2d}/{row['sae_at_risk']:4d} ({row['sae_rate_pct']:5.2f}%) | "
            f"deaths={row['deaths_affected']}"
        )
    print("\nBoxed-Warning AESI SAE counts by modality:")
    for mod, counts in sorted(report["aesi_counts_by_modality"].items()):
        print(f"  {mod}: {counts}")


if __name__ == "__main__":
    main()
