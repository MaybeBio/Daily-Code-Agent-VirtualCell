#!/usr/bin/env python3
"""Run pre-registered Seal #30 multi-modal spatial L-R & JAK1-escape niche audit."""

from __future__ import annotations

import json

from vitiligo.models.spatial_lr_niche import (
    DEFAULT_OUT_JSON,
    DEFAULT_OUT_MD,
    run_spatial_lr_niche_validation,
)


def main() -> None:
    payload = run_spatial_lr_niche_validation(
        output_json=DEFAULT_OUT_JSON,
        output_md=DEFAULT_OUT_MD,
    )
    print(json.dumps(payload["summary"], indent=2))
    print(f"Wrote JSON: {DEFAULT_OUT_JSON}")
    print(f"Wrote MD:   {DEFAULT_OUT_MD}")


if __name__ == "__main__":
    main()
