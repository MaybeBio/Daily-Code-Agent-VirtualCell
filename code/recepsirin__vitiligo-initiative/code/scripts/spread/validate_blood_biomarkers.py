#!/usr/bin/env python3
"""Run PREREG-BLOOD-ACTIVITY-2026-V1 across GSE186928, GSE205751, GSE282793, and GSE231794.

Verifies the SHA-256 pre-registration seal first, then runs the locked multi-cohort
peripheral blood / PBMC replication and writes docs/spread/data/blood-biomarker-validation.json.

Usage:
    python scripts/spread/validate_blood_biomarkers.py
"""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

from vitiligo.models.blood_activity import (
    evaluate_blood_replication,
    load_gse186928_pairs,
    load_gse205751_tcells,
    load_gse231794_reference_donors,
    load_gse282793_donors,
)

ROOT = Path(__file__).resolve().parent.parent.parent
PREREG_DOC = ROOT / "docs" / "spread" / "blood-biomarker-preregistration.md"
SEAL_FILE = ROOT / "forecasts" / "blood-biomarker-preregistration.sha256"
OUT_PATH = ROOT / "docs" / "spread" / "data" / "blood-biomarker-validation.json"


def _verify_seal() -> str:
    sealed_hash = SEAL_FILE.read_text(encoding="utf-8").split()[0]
    text = PREREG_DOC.read_text(encoding="utf-8")
    original = re.sub(r"## Amendments\n\n[\s\S]*\Z", "## Amendments\n\nNone yet.\n", text)
    actual = hashlib.sha256(original.encode("utf-8")).hexdigest()
    if actual != sealed_hash:
        raise RuntimeError(f"Pre-registration seal mismatch: expected {sealed_hash}, got {actual}")
    return sealed_hash


def main() -> None:
    sha = _verify_seal()
    print(f"Pre-registration seal verified: {sha[:12]}...")

    print("Loading GSE186928 (5 matched NSV vs HC PBMC RNA-seq pairs)...")
    g18 = load_gse186928_pairs()
    print("Loading GSE205751 (3 NSV vs 3 HC purified peripheral T-cell microarrays)...")
    g20 = load_gse205751_tcells()
    print("Streaming GSE282793 (11 independent NSV PBMC Multiome GEX donors)...")
    g28 = load_gse282793_donors()
    print("Streaming GSE231794 (8 reference PV/HC PBMC donors under identical QC)...")
    g23 = load_gse231794_reference_donors()

    report = evaluate_blood_replication(
        gse186928_pairs=g18,
        gse205751_samples=g20,
        gse282793_donors=g28,
        gse231794_donors=g23,
        prereg_sha256=sha,
    )
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    c = report["cohorts"]
    b1 = report["b1_peripheral_ifn_jak"]
    b2 = report["b2_peripheral_treg_depletion"]
    b3 = report["b3_singlecell_pbmc_replication"]
    dec = report["decision"]

    print(
        f"\nCohorts: GSE186928 ({c['gse186928_pairs']} pairs), GSE205751 ({c['gse205751_samples']} T-cell samples), "
        f"GSE282793 ({c['gse282793_nsv_donors']} NSV donors, {c['gse282793_total_qc_cells']:,} QC cells), "
        f"GSE231794 ref ({c['gse231794_ref_donors']} donors, {c['gse231794_total_qc_cells']:,} QC cells)"
    )
    print(
        f"\nB1 Peripheral IFN_JAK (NSV > HC): Stouffer Z={b1['stouffer_z']:+.2f}, p={b1['stouffer_p_one_sided']:.4f} "
        f"| GSE186928 med_diff={b1['gse186928_paired']['median_diff']:+.4f} (p={b1['gse186928_paired']['p_value']:.4f}) "
        f"| GSE205751 g={b1['gse205751_tcells']['hedges_g']:+.2f}, AUROC={b1['gse205751_tcells']['auroc']:.3f} (p={b1['gse205751_tcells']['p_value']:.4f}) -> pass={b1['pass']}"
    )
    print(
        f"B2 Peripheral Treg Depletion (NSV < HC): Stouffer Z={b2['stouffer_z']:+.2f}, p={b2['stouffer_p_one_sided']:.4f} "
        f"| GSE186928 med_diff={b2['gse186928_paired']['median_diff']:+.4f} (p={b2['gse186928_paired']['p_value']:.4f}) "
        f"| GSE205751 g={b2['gse205751_tcells']['hedges_g']:+.2f}, AUROC={b2['gse205751_tcells']['auroc']:.3f} (p={b2['gse205751_tcells']['p_value']:.4f}) -> pass={b2['pass']}"
    )
    print(
        f"B3a SC CD4+ share: GSE282793 NSV med={b3['cd4_share']['gse282793_nsv_median']:.3f} "
        f"vs GSE231794 PV med={b3['cd4_share']['gse231794_pv_median']:.3f} / HC med={b3['cd4_share']['gse231794_hc_median']:.3f} "
        f"(p={b3['cd4_share']['mw_vs_hc_p_one_sided']:.4f}, closer_to_pv={b3['cd4_share']['closer_to_pv_than_hc']}) -> pass={b3['cd4_share']['pass_gate']}"
    )
    print(
        f"B3a SC Treg share: GSE282793 NSV med={b3['treg_share']['gse282793_nsv_median']:.4f} "
        f"vs GSE231794 PV med={b3['treg_share']['gse231794_pv_median']:.4f} / HC med={b3['treg_share']['gse231794_hc_median']:.4f} "
        f"(p={b3['treg_share']['mw_vs_hc_p_one_sided']:.4f})"
    )
    print(
        f"\nVERDICTS: Outcome1={dec['outcome1_blood_verdict']} | Treg={dec['treg_depletion_verdict']} | SC={dec['sc_lineage_verdict']}"
    )
    print(f"Wrote {OUT_PATH.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
