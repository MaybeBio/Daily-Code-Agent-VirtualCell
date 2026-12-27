#!/usr/bin/env python3
"""Run Seal #29: Single-cell NNLS compartment deconvolution on 105 1 mm vitiligo biopsies.

Implements ``PREREG-BIOPSY-COMPARTMENT-DECONV-GSE311770-2026-V1`` (Apache-2.0) and writes:
- ``docs/durability/data/biopsy-compartment-deconv-validation.json``
- ``docs/durability/biopsy-compartment-deconv-result.md``
"""

from __future__ import annotations

from vitiligo.models.biopsy_deconvolution import (
    DEFAULT_OUT_JSON,
    DEFAULT_OUT_MD,
    run_biopsy_deconvolution_audit,
)


def main() -> int:
    res = run_biopsy_deconvolution_audit()
    s = res["summary"]
    print(
        f"Seal #29 ({res['prereg_id']}) complete: {s['gates_passed']}/{s['gates_total']} gates PASS "
        f"(pass={s['passing_gates']}, fail={s['failing_gates']}; D3={s['d3_translational_verdict']})"
    )
    print(f"Wrote {DEFAULT_OUT_JSON}")
    print(f"Wrote {DEFAULT_OUT_MD}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
