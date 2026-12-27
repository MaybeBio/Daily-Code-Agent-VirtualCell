"""Recompute disease-activity and spread endpoint counts across registered vitiligo trials.

Usage:
    python scripts/spread/audit_activity_endpoints.py
"""

from __future__ import annotations

import json
from datetime import UTC, datetime
from pathlib import Path

from vitiligo.reports.spread_endpoints import audit_spread_endpoints

OUT_JSON = Path("docs/spread/data/activity-endpoints.json")


def main() -> None:
    payload = audit_spread_endpoints()
    payload["generated_at"] = datetime.now(UTC).isoformat()

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    print("=== All Registered Vitiligo Trials (non-publication) ===")
    print(json.dumps(payload["all_registries"], indent=2))
    print("\n=== ClinicalTrials.gov Vitiligo Trials ===")
    print(json.dumps(payload["ctgov"], indent=2))
    print(f"\nWrote {OUT_JSON} ({len(payload['interventional_records'])} interventional records)")


if __name__ == "__main__":
    main()
