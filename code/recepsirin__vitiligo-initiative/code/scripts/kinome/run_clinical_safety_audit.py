#!/usr/bin/env python3
"""Run deterministic ClinicalTrials.gov v2 posted AE safety audit for 18 Kinome leads.

Usage:
    python scripts/kinome/run_clinical_safety_audit.py
    python scripts/kinome/run_clinical_safety_audit.py --offline
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from vitiligo.kinome.clinical_safety_audit import (
    render_clinical_safety_markdown,
    run_kinome_clinical_safety_audit,
)

ROOT = Path(__file__).resolve().parent.parent.parent
DEFAULT_JSON_OUT = ROOT / "docs" / "kinome" / "data" / "kinome-clinical-safety-audit.json"
DEFAULT_MD_OUT = ROOT / "docs" / "kinome" / "kinome-clinical-safety-audit.md"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--json-out", default=str(DEFAULT_JSON_OUT))
    parser.add_argument("--md-out", default=str(DEFAULT_MD_OUT))
    args = parser.parse_args()

    res = run_kinome_clinical_safety_audit(allow_network=not args.offline)
    json_path = Path(args.json_out)
    md_path = Path(args.md_out)
    json_path.parent.mkdir(parents=True, exist_ok=True)
    md_path.parent.mkdir(parents=True, exist_ok=True)
    json_path.write_text(
        json.dumps(res, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    md_path.write_text(render_clinical_safety_markdown(res), encoding="utf-8")

    s = res["summary"]
    print(
        f"Clinical AE Safety Audit: {s['n_leads_with_posted_ctgov_ae']}/{s['n_leads_audited']} leads "
        f"with posted CT.gov results | {s['total_posted_trials_audited']} trials | "
        f"{s['total_active_participants_at_risk']:,} active N vs {s['total_control_participants_at_risk']:,} ctrl N | "
        f"pigmentation/vitiligo active events={s['total_active_pigmentation_or_vitiligo_events']}"
    )
    print(f"Wrote {json_path} and {md_path}")


if __name__ == "__main__":
    main()
