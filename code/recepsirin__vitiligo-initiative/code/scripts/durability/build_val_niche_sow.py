#!/usr/bin/env python3
"""Generate turnkey VAL-NICHE-2026-V1 Lab/CRO SOW, Reagent BOM, and blinded plate layouts.

Usage:
    python scripts/durability/build_val_niche_sow.py
"""

from __future__ import annotations

import json
from pathlib import Path

from vitiligo.models.wetlab_sow import (
    DEFAULT_POWER_JSON,
    DEFAULT_SOW_JSON,
    DEFAULT_SOW_MD,
    build_val_niche_sow_package,
    render_val_niche_sow_markdown,
)

ROOT = Path(__file__).resolve().parent.parent.parent


def main() -> None:
    pkg = build_val_niche_sow_package(ROOT / DEFAULT_POWER_JSON)
    out_json = ROOT / DEFAULT_SOW_JSON
    out_md = ROOT / DEFAULT_SOW_MD
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(pkg, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    out_md.write_text(render_val_niche_sow_markdown(pkg), encoding="utf-8")
    print(
        f"Wrote {out_json.relative_to(ROOT)} ({out_json.stat().st_size:,} bytes) & "
        f"{out_md.relative_to(ROOT)} ({out_md.stat().st_size:,} bytes)"
    )


if __name__ == "__main__":
    main()
