#!/usr/bin/env python3
"""Run PREREG-TRM-SC-DECONV-2026-V1 on GSE298871_RAW.tar.

Verifies the SHA-256 pre-registration seal first, then executes the locked
single-cell compartment deconvolution across all 17 GSE298871 whole-skin
vitiligo biopsies and writes docs/durability/data/trm-singlecell-deconvolution.json.

Usage:
    python scripts/durability/validate_trm_deconvolution.py
"""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

from vitiligo.models.trm_deconvolution import run_gse298871_deconvolution

ROOT = Path(__file__).resolve().parent.parent.parent
PREREG_DOC = ROOT / "docs" / "durability" / "trm-singlecell-deconvolution-preregistration.md"
SEAL_FILE = ROOT / "forecasts" / "trm-singlecell-deconvolution-preregistration.sha256"
TAR_PATH = ROOT / "data" / "geo" / "GSE298871" / "GSE298871_RAW.tar"
OUT_PATH = ROOT / "docs" / "durability" / "data" / "trm-singlecell-deconvolution.json"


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
    report = run_gse298871_deconvolution(TAR_PATH, prereg_sha256=sha)
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    c = report["cohort"]
    h1 = report["h1_endothelial_s1pr1"]
    h2 = report["h2_compartment_trm_rescue"]
    h3 = report["h3_mcsc_replication"]
    h4 = report["h4_positive_control_melanocyte_loss"]
    dec = report["decision"]

    print(
        f"\nGSE298871: {c['n_samples']} samples ({c['n_ls']} LS, {c['n_nl']} NL, {c['n_hc']} HC), "
        f"{c['total_cells_qc']:,} QC cells ({c['total_endothelial_cells']:,} endo, "
        f"{c['total_t_cells']:,} T cells, {c['total_epidermal_proxy_cells']:,} epidermal proxy)"
    )
    print(
        f"H4 Positive Control (melanocyte loss LS<HC): AUROC={h4['whole_skin_s_mel_diff_ls_vs_hc']['auroc']:.3f}, "
        f"p={h4['whole_skin_s_mel_diff_ls_vs_hc']['p_value']:.4f} -> pass={h4['pass']}"
    )
    print(
        f"H1a Endothelial S1PR1 share: {h1['pooled_endothelial_share'] * 100:.1f}% "
        f"({h1['pooled_s1pr1_umi_endothelial']:.0f}/{h1['pooled_s1pr1_umi_total']:.0f} UMIs) vs "
        f"T cells {h1['pooled_t_cell_share'] * 100:.1f}% ({h1['pooled_s1pr1_umi_t_cell']:.0f} UMIs); "
        f"paired Wilcoxon p={h1['h1a_paired_endo_gt_t']['p_value']:.2e} -> pass={h1['h1a_pass']}"
    )
    print(
        f"H1b Removal S1PR1 CP10K median drop: {h1['h1b_median_s1pr1_cp10k_reduction_frac'] * 100:.1f}%, "
        f"Wilcoxon p={h1['h1b_paired_ws_gt_non_endo']['p_value']:.2e} -> pass={h1['h1b_pass']}"
    )
    print("\nH2 Sealed S_TRM LS vs HC by compartment:")
    for comp, stats_d in h2["by_compartment"].items():
        r = stats_d["s_trm_ls_vs_hc"]
        cg = stats_d["score_core_geom_ls_vs_hc"]
        p_nl = stats_d["s_trm_ls_vs_nl_paired"]
        print(
            f"  {comp:16s} | S_TRM LS vs HC: AUROC={r['auroc']:.3f}, g={r['hedges_g']:+.2f}, p={r['p_value']:.4f} | "
            f"core_geom AUROC={cg['auroc']:.3f} | paired LS>NL frac={p_nl['frac_expected']:.2f} (p={p_nl['p_value']:.4f})"
        )
    print(
        f"H2b log_circ whole_skin > epidermal_proxy: "
        f"{h2['h2b_log_circ_ws_gt_epidermal']['a_median']:.3f} vs {h2['h2b_log_circ_ws_gt_epidermal']['b_median']:.3f}, "
        f"p={h2['h2b_log_circ_ws_gt_epidermal']['p_value']:.2e} -> pass={h2['h2b_pass']}"
    )
    print(
        f"\nH3 Sealed S_McSC whole_skin LS<HC: AUROC={h3['whole_skin_s_mcsc_ls_vs_hc']['auroc']:.3f}, "
        f"g={h3['whole_skin_s_mcsc_ls_vs_hc']['hedges_g']:+.2f}, "
        f"p={h3['whole_skin_s_mcsc_ls_vs_hc']['p_value']:.4f} "
        f"(lineage AUROC={h3['whole_skin_s_mcsc_lineage_ls_vs_hc']['auroc']:.3f}, "
        f"niche AUROC={h3['whole_skin_s_mcsc_niche_ls_vs_hc']['auroc']:.3f}) -> pass={h3['h3_pass']}"
    )
    print(
        f"\nVERDICTS: T_RM={dec['trm_deconvolution_verdict']} | McSC={dec['mcsc_replication_verdict']}"
    )
    print(f"Wrote {OUT_PATH.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
