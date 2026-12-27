"""Run the pre-registered cross-cohort S_TRM validation (PREREG-TRM-CROSSCOHORT-2026-V1).

Usage:
    python scripts/durability/validate_trm_cohorts.py
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

from vitiligo.models.trm_validation import run_preregistered_validation

PREREG_DOC = Path("docs/durability/trm-cross-cohort-preregistration.md")
PREREG_SEAL = Path("forecasts/trm-cross-cohort-preregistration.sha256")
OUT_JSON = Path("docs/durability/data/trm-cross-cohort-validation.json")


def main() -> None:
    # Verify pre-registration seal before executing
    sealed_hash = PREREG_SEAL.read_text().split()[0]
    actual_hash = hashlib.sha256(PREREG_DOC.read_bytes()).hexdigest()
    if actual_hash != sealed_hash:
        raise RuntimeError(
            f"Pre-registration seal mismatch! Expected {sealed_hash}, got {actual_hash}"
        )

    result = run_preregistered_validation()
    result["preregistration_sha256"] = sealed_hash

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

    dec = result["decision"]
    print(f"=== VERDICT: {dec['verdict']} (full_pass={dec['full_pass']}) ===")
    print("Decision gates:", json.dumps(dec, indent=2))

    f1 = result["feasibility_1mm_gse311770"]
    print(
        f"\n1mm Biopsy Feasibility (GSE311770): "
        f"core genes median CPM>=1 = {f1['core_genes_median_cpm_ge1_in_ls_or_pl']}/{f1['total_core_genes']}, "
        f"samples >=9 core CPM>0 = {f1['frac_ls_pl_samples_detecting_ge9_core_gt0'] * 100:.1f}% "
        f"-> H1a={f1['h1a_pass']}"
    )

    print("\n--- Primary Sealed S_TRM Contrasts ---")
    for c in result["primary_contrasts_sealed_s_trm"]:
        extra = (
            f"frac>0={c['frac_case_gt_control'] * 100:.1f}%"
            if c["paired"]
            else f"AUROC={c['auroc']:.3f}"
        )
        print(
            f"  {c['series']:9s} {c['contrast_id']:18s} "
            f"n=({c['n_case']},{c['n_control']}) "
            f"case={c['case_median']:+.4f} ctrl={c['control_median']:+.4f} "
            f"Δ={c['median_diff']:+.4f} g={c['hedges_g']:+.3f} "
            f"p={c['p_value']:.4g} {extra}"
        )

    meta = result["cross_cohort_meta_sealed_s_trm"]
    print(
        f"\nCross-cohort Stouffer meta (4 independent cohorts): "
        f"positive={meta['n_cohorts_positive_hedges_g']}/4, "
        f"Z={meta['stouffer_z']:+.3f}, p={meta['stouffer_p_one_sided']:.4g}"
    )

    print("\n--- Secondary Diagnostics (Stouffer 4-cohort Z & p) ---")
    for m in ("log_trm", "log_circ", "log_hk", "score_core", "score_geom", "score_core_geom"):
        sm = result["secondary_diagnostics"][f"{m}_stouffer"][0]
        gse31_ls = result["secondary_diagnostics"][m][0]
        gse31_pl = result["secondary_diagnostics"][m][1]
        print(
            f"  {m:16s} | 4-cohort Stouffer Z={sm['stouffer_z']:+.3f} (p={sm['stouffer_p_one_sided']:.4g}) "
            f"| GSE311770 LS-NL g={gse31_ls['hedges_g']:+.3f} (p={gse31_ls['p_value']:.4g}) "
            f"| PL-NL g={gse31_pl['hedges_g']:+.3f} (p={gse31_pl['p_value']:.4g})"
        )

    print("\n--- Positive Control: Melanocyte Loss (LS < Control) ---")
    for mc in result["melanocyte_positive_control"]:
        print(
            f"  {mc['series']:9s} {mc['contrast_id']:18s} "
            f"Δ={mc['median_diff']:+.3f} g={mc['hedges_g']:+.3f} p={mc['p_value']:.4g}"
        )

    print("\n--- GSE311770 Per-Gene 1mm Biopsy Table ---")
    for row in f1["per_gene"]:
        print(
            f"  {row['gene']:7s} ({row['panel']:12s}) "
            f"med[LS={row['median_cpm_ls']:6.1f}, PL={row['median_cpm_pl']:6.1f}, "
            f"NL={row['median_cpm_nl']:6.1f}, HC={row['median_cpm_hc']:6.1f}] "
            f">0:{row['frac_gt0_ls_pl'] * 100:5.1f}% >=1:{row['frac_ge1_ls_pl'] * 100:5.1f}% "
            f"LFC(LS/NL)={row['paired_lfc_ls_vs_nl']:+.2f}(p={row['wilcoxon_p_ls_gt_nl']:.3g}) "
            f"LFC(PL/NL)={row['paired_lfc_pl_vs_nl']:+.2f}(p={row['wilcoxon_p_pl_gt_nl']:.3g})"
        )

    print(f"\nSaved full JSON results to {OUT_JSON}")


if __name__ == "__main__":
    main()
