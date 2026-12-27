"""Export the deterministic validation & safety ledger for the Hugging Face Space.

    python scripts/export_space_validations.py
    python scripts/export_space_validations.py --out exports/validation_ledger.json

Assembles the live SHA-256 verification of all pre-registration seals, all
curated causal-ladder mechanistic hypotheses, all pre-registered biomarker /
proteomics / repertoire / spatial / perturbation / blood audits, the Outcome 1
global disease-activity endpoint audit, the Outcome 4 30-trial CT.gov safety
audit, and the hybrid retrieval benchmark into strict RFC 8259 JSON
(``allow_nan=False``).

Run ``python scripts/generate_hf_space.py --sync`` afterward to copy
``exports/validation_ledger.json`` into ``exports/hf_space/`` and verify every
file loaded by the static Space.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from vitiligo.reports.validation_ledger import DEFAULT_ROOT, build_validation_ledger

DEFAULT_OUT = DEFAULT_ROOT / "exports" / "validation_ledger.json"


def build(root: Path = DEFAULT_ROOT) -> dict[str, Any]:
    ledger = build_validation_ledger(root=root)
    return {
        "title": "Vitiligo Initiative — Pre-Registration, Mechanism & Safety Validation Ledger",
        "produced_by": "scripts/export_space_validations.py (vitiligo.reports.validation_ledger)",
        **ledger,
    }


def serialize(payload: dict[str, Any]) -> bytes:
    text = json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    if json.loads(text) != payload:
        raise SystemExit("serialized validation ledger does not round-trip; not writing")
    return text.encode("utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT, help=f"default: {DEFAULT_OUT}")
    args = parser.parse_args()

    payload = build()
    data = serialize(payload)
    out: Path = args.out
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(data)

    seals = payload["seals"]
    mechs = payload["mechanisms"]
    audits = payload["biomarker_and_perturbation_audits"]
    print(
        f"wrote {out} ({len(data):,} bytes): "
        f"{seals['verified']}/{seals['total']} seals verified, "
        f"{mechs['total']} mechanisms, {len(audits)} biomarker/perturbation audits"
    )


if __name__ == "__main__":
    main()
