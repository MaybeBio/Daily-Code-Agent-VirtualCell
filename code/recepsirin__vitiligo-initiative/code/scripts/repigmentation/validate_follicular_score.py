"""Run the pre-registered follicular McSC reservoir validation (PREREG-MCSC-2026-V1).

Usage:
    python scripts/repigmentation/validate_follicular_score.py
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

from vitiligo.models.follicular_score import run_preregistered_mcsc_validation

PREREG_DOC = Path("docs/repigmentation/follicular-reservoir-preregistration.md")
PREREG_SEAL = Path("forecasts/follicular-reservoir-preregistration.sha256")
OUT_JSON = Path("docs/repigmentation/data/follicular-reservoir-validation.json")


def main() -> None:
    sealed_hash = PREREG_SEAL.read_text().split()[0]
    actual_hash = hashlib.sha256(PREREG_DOC.read_bytes()).hexdigest()
    if actual_hash != sealed_hash:
        raise RuntimeError(
            f"Pre-registration seal mismatch! Expected {sealed_hash}, got {actual_hash}"
        )

    result = run_preregistered_mcsc_validation()
    result["preregistration_sha256"] = sealed_hash

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

    dec = result["decision"]
    print(f"=== VERDICT: {dec['verdict']} (full_pass={dec['full_pass']}) ===")
    print("Decision gates:", json.dumps(dec, indent=2))

    f1 = result["feasibility_1mm_gse311770"]
    print(
        f"\nF1a 1mm Biopsy Feasibility (GSE311770): "
        f"McSC genes median CPM>=1 = {f1['mcsc_genes_median_cpm_ge1_in_ls_or_pl']}/{f1['total_mcsc_genes']}, "
        f"samples >=10 McSC CPM>0 = {f1['frac_ls_pl_samples_detecting_ge10_mcsc_gt0'] * 100:.1f}% "
        f"-> F1a={f1['f1a_pass']}"
    )

    for metric in ("s_mcsc", "s_mcsc_lineage", "s_mcsc_niche", "s_mel_diff"):
        ev = result["cross_cohort_depletion"][metric]
        print(
            f"\n--- F2 Cross-Cohort Lesional Depletion: {metric} "
            f"(depleted={ev['n_independent_cohorts_depleted']}/4, "
            f"Stouffer Z={ev['stouffer_z']:+.3f}, p={ev['stouffer_p_one_sided']:.4g}) ---"
        )
        for c in ev["contrasts"]:
            extra = (
                f"frac_LS<ctrl={c['frac_case_lt_control'] * 100:.1f}%"
                if c["paired"]
                else f"AUROC={c['auroc']:.3f}"
            )
            print(
                f"  {c['series']:9s} {c['contrast_id']:18s} "
                f"LS={c['case_median']:.4f} ctrl={c['control_median']:.4f} "
                f"Δ={c['median_diff']:+.4f} g={c['hedges_g']:+.3f} "
                f"p={c['p_value']:.4g} {extra}"
            )

    print("\n--- F3 Spatial Gradient PL vs LS (two-sided) ---")
    for r in result["spatial_gradient_pl_vs_ls"]:
        frac_gt = (1.0 - r["frac_case_lt_control"]) * 100.0
        print(
            f"  {r['series']:9s} {r['metric']:14s} n={r['n_pairs']} "
            f"PL={r['case_median']:.4f} LS={r['control_median']:.4f} "
            f"Δ={r['median_diff']:+.4f} g={r['hedges_g']:+.3f} p={r['p_value']:.4g} "
            f"(PL>LS ~{frac_gt:.1f}%)"
        )

    print("\n--- F4 Exploratory First Check: GSE256271 (n = 4 NB-UVB pairs) ---")
    fc = result["first_check_gse256271"]
    for m in ("s_mcsc", "s_mcsc_lineage", "s_mel_diff"):
        s = fc[m]
        print(
            f"  {m:14s}: Resp={s['responding_median']:.4f} NonResp={s['nonresponding_median']:.4f} "
            f"Δ={s['median_diff']:+.4f} g_z={s['hedges_g_z']:+.3f} "
            f"Resp>Non={s['n_responding_gt_nonresponding']}/4 p={s['wilcoxon_p_one_sided']:.4g}"
        )

    print("\n--- GSE311770 Per-Gene 1mm Biopsy Table (McSC + MelDiff) ---")
    for row in f1["per_gene"]:
        if row["panel"] == "housekeeping":
            continue
        print(
            f"  {row['gene']:7s} ({row['panel']:12s}) "
            f"med[LS={row['median_cpm_ls']:6.1f}, PL={row['median_cpm_pl']:6.1f}, "
            f"NL={row['median_cpm_nl']:6.1f}, HC={row['median_cpm_hc']:6.1f}] "
            f">0:{row['frac_gt0_ls_pl'] * 100:5.1f}% >=1:{row['frac_ge1_ls_pl'] * 100:5.1f}% "
            f"LFC(LS/NL)={row['paired_lfc_ls_vs_nl']:+.2f}(p={row['wilcoxon_p_ls_lt_nl']:.3g}) "
            f"LFC(PL/NL)={row['paired_lfc_pl_vs_nl']:+.2f}(p={row['wilcoxon_p_pl_lt_nl']:.3g})"
        )

    print(f"\nSaved full JSON results to {OUT_JSON}")


if __name__ == "__main__":
    main()
