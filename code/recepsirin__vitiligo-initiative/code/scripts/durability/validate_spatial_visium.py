#!/usr/bin/env python3
"""Run pre-registered 8 um Visium HD spatial validation on GSE326094.

Verifies the SHA-256 cryptographic seal of
``docs/durability/spatial-visium-preregistration.md`` before streaming
``data/geo/GSE326094/GSE326094_RAW.tar`` and writes deterministic results to
``docs/durability/data/spatial-visium-validation.json``.
"""

from __future__ import annotations

import hashlib
import json
import re
import sys
from pathlib import Path

from vitiligo.models.spatial_visium import (
    DEFAULT_GSE326094_TAR,
    DEFAULT_OUTPUT_JSON,
    DEFAULT_PREREG_DOC,
    DEFAULT_PREREG_SEAL,
    evaluate_spatial_visium,
    load_gse326094_visium_hd,
)


def _verify_seal(doc_path: Path, seal_path: Path) -> str:
    text = doc_path.read_text(encoding="utf-8")
    sealed_hash = seal_path.read_text(encoding="utf-8").split()[0]
    original = re.sub(r"## Amendments\n\n[\s\S]*\Z", "## Amendments\n\nNone yet.\n", text)
    actual = hashlib.sha256(original.encode("utf-8")).hexdigest()
    if actual != sealed_hash:
        raise RuntimeError(
            f"Pre-registration seal mismatch for {doc_path}: expected {sealed_hash}, got {actual}"
        )
    return sealed_hash


def main() -> int:
    sha = _verify_seal(DEFAULT_PREREG_DOC, DEFAULT_PREREG_SEAL)
    print(f"Pre-registration seal verified: {sha[:12]}...")

    print("Streaming GSE326094 8 um Visium HD spatial matrix...")
    tracked = load_gse326094_visium_hd(DEFAULT_GSE326094_TAR)

    print(f"Evaluating {tracked.n_bins:,} 8 um bins for {tracked.sample_id}...")
    report = evaluate_spatial_visium(tracked, prereg_sha256=sha)

    DEFAULT_OUTPUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    DEFAULT_OUTPUT_JSON.write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )

    ds = report["dataset"]
    s1a = report["s1_spatial_s1pr1"]["s1a_zone_enrichment"]
    s1b = report["s1_spatial_s1pr1"]["s1b_8um_subcellular_coexpression"]
    s1c = report["s1_spatial_s1pr1"]["s1c_epidermal_exclusion_and_depth"]
    s2a = report["s2_spatial_mcsc"]["s2a_epidermal_localization"]
    s2b = report["s2_spatial_mcsc"]["s2b_pigment_depleted_vs_retained_epidermis"]
    s3 = report["s3_chemokine_interface"]
    s4 = report["s4_laminin332_axis"]
    dec = report["decision"]

    print(
        f"\nDataset: {ds['sample_id']} | {ds['n_bins_8um']:,} 8 um bins | "
        f"{ds['n_tiles_32um_qc']:,} QC 32 um tiles | zones={ds['zone_counts_32um']}"
    )
    s1a_ratio_str = (
        f"{s1a['fold_vasc_over_epi']:.2f}x" if s1a["fold_vasc_over_epi"] is not None else "inf"
    )
    s1b_ratio_str = (
        f"{s1b['ratio_endo_over_tcell']:.2f}x"
        if s1b["ratio_endo_over_tcell"] is not None
        else "inf (0 T-cell)"
    )
    print(
        f"S1a S1PR1 vasc vs epi: {s1a['mean_s1pr1_cp10k_dermal_vascular']:.2f} vs "
        f"{s1a['mean_s1pr1_cp10k_epidermis']:.2f} CP10K ({s1a_ratio_str}, "
        f"MW p={s1a['mw_p_one_sided']:.2e}, 256um block p={s1a['block_256um_paired']['p_value']:.2e} "
        f"[n={s1a['block_256um_paired']['n_paired_blocks']}]) -> pass={s1a['pass']}"
    )
    print(
        f"S1b 8 um S1PR1+ bins ({s1b['n_s1pr1_pos_bins_8um']:,}): endo={s1b['frac_coexpr_endo']:.1%} "
        f"({s1b['n_coexpr_endo']}) vs T-cell={s1b['frac_coexpr_tcell']:.1%} ({s1b['n_coexpr_tcell']}) "
        f"({s1b_ratio_str}, McNemar p={s1b['mcnemar_binom_p_one_sided']:.2e}) -> pass={s1b['pass']}"
    )
    print(
        f"S1c S1PR1 epi UMI share={s1c['s1pr1_frac_by_zone']['epidermis']:.1%}, "
        f"med depth={s1c['median_dist_to_epidermis_um']:.1f} um -> pass={s1c['pass']}"
    )
    print(
        f"S2a S_McSC epi vs stroma: med {s2a['median_s_mcsc_epidermis']:.3f} vs "
        f"{s2a['median_s_mcsc_dermal_stroma']:.3f} (MW p={s2a['mw_p_one_sided']:.2e}, "
        f"block p={s2a['block_256um_paired']['p_value']:.2e}) -> pass={s2a['pass']}"
    )
    print(
        f"S2b Epi depleted ({s2b['n_epidermis_depleted_tiles']:,}) vs retained "
        f"({s2b['n_epidermis_retained_tiles']:,}): med S_McSC {s2b['median_s_mcsc_depleted']:.3f} "
        f"vs {s2b['median_s_mcsc_retained']:.3f} (MW p={s2b['mw_p_one_sided']:.2e})"
    )
    print(
        f"S3 Dermal chemokine+ ({s3['n_dermal_chemokine_pos_tiles']:,}) vs neg depth: "
        f"med {s3['median_dist_chem_pos_um']:.1f} vs {s3['median_dist_chem_neg_um']:.1f} um "
        f"(MW p={s3['mw_p_one_sided']:.2e}, block p={s3['block_256um_paired']['p_value']:.2e}) -> pass={s3['pass']}"
    )
    print(
        f"S4 LAM332 epi vs stroma: {s4['mean_lam332_cp10k_epidermis']:.1f} vs "
        f"{s4['mean_lam332_cp10k_dermal_stroma']:.1f} CP10K (block p={s4['block_256um_paired']['p_value']:.2e})"
    )
    print(
        f"\nVERDICTS: S1={dec['s1_spatial_s1pr1_verdict']} | "
        f"S2={dec['s2_spatial_mcsc_verdict']} | S3={dec['s3_spatial_interface_verdict']}"
    )
    print(f"Wrote {DEFAULT_OUTPUT_JSON} ({DEFAULT_OUTPUT_JSON.stat().st_size / 1024:.1f} KB)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
