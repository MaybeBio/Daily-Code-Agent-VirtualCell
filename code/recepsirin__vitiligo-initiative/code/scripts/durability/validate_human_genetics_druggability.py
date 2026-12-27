#!/usr/bin/env python3
"""Run pre-registered Seal #31 human genetics, gnomAD constraint, repurposing & CT.gov safety audit."""

from __future__ import annotations

import json

from vitiligo.models.human_genetics_druggability import (
    DEFAULT_OUT_JSON,
    DEFAULT_OUT_MD,
    evaluate_seal31_audit,
)


def main() -> None:
    payload = evaluate_seal31_audit(
        output_json=DEFAULT_OUT_JSON,
        output_md=DEFAULT_OUT_MD,
    )
    print(json.dumps(payload["summary"], indent=2))
    print(f"Wrote JSON: {DEFAULT_OUT_JSON}")
    print(f"Wrote MD:   {DEFAULT_OUT_MD}")


if __name__ == "__main__":
    main()
