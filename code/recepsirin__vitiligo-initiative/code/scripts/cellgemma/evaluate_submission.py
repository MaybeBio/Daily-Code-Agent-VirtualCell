#!/usr/bin/env python3
"""Evaluate an external virtual-cell perturbation submission on Vitiligo-Bench v1.0.

Usage:
    # Rebuild committed ground truth, reference leaderboard JSON, SVG, and example template
    python scripts/cellgemma/evaluate_submission.py --build-reference

    # Score any external model's predictions JSON deterministically offline
    python scripts/cellgemma/evaluate_submission.py \\
        --submission path/to/predictions.json \\
        --out scorecard.json
"""

from __future__ import annotations

import argparse
import json
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from vitiligo.cellgemma.benchmark import IFN_JAK_MODULE
from vitiligo.cellgemma.immune_benchmark import (
    TRACK2B_NEG_EXPRESSED_T,
    TRACK2B_NEG_SKIN,
    TRACK2B_POS_TARGETS,
    TRM_CYTOTOXIC_MODULE,
)
from vitiligo.cellgemma.leaderboard import (
    BENCHMARK_VERSION,
    GSE272551_CEILINGS,
    TASK2_PREREG_NEG,
    TASK2_PREREG_POS,
    TASK4_HC_DONORS,
    TASK4_PV_DONORS,
    build_reference_leaderboard,
    evaluate_submission,
    render_leaderboard_svg,
)

ROOT = Path(__file__).resolve().parent.parent.parent
BENCH_DIR = ROOT / "docs" / "benchmark"
DEFAULT_GT_JSON = BENCH_DIR / "gse272551-deg-ground-truth.json"
DEFAULT_LB_JSON = BENCH_DIR / "vitiligo-bench-leaderboard.json"
DEFAULT_LB_SVG = BENCH_DIR / "fig_vitiligo_bench_leaderboard.svg"
DEFAULT_EXAMPLE_JSON = BENCH_DIR / "example-null-submission.json"


def export_ground_truth(out_path: Path) -> dict[str, Any]:
    """Export the exact GSE272551 DESeq2 DEG ground-truth table for offline scoring."""
    from vitiligo.cellgemma.baselines import load_gse272551_ground_truth

    gt_raw = load_gse272551_ground_truth()
    arms: dict[str, Any] = {}
    for arm in ("crisaborole", "PF-07038124"):
        degs = gt_raw[arm]
        arms[arm] = {
            "n_degs": len(degs),
            "biological_ceiling_rtot": GSE272551_CEILINGS[arm]["r_tot"],
            "biological_ceiling_rsb": GSE272551_CEILINGS[arm]["r_sb"],
            "degs": {
                g: {
                    "log2fc": round(float(d.log2fc), 6),
                    "padj": float(d.padj),
                    "pvalue": float(d.pvalue),
                    "base_mean": round(float(d.base_mean), 4),
                }
                for g, d in sorted(degs.items())
            },
        }
    payload = {
        "schema_version": "1.0",
        "benchmark_version": BENCHMARK_VERSION,
        "cohort": "GSE272551",
        "system": "3D pigmented human skin equivalent (MatTek MEL-300-B, 72 h PDE4i vs DMSO)",
        "generated_at": datetime.now(UTC).isoformat(),
        "license": "Apache-2.0",
        "arms": arms,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(
        json.dumps(payload, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return payload


def build_example_null_submission(gt: dict[str, Any]) -> dict[str, Any]:
    """Build a minimal zero-shift reference submission illustrating the exact JSON schema."""
    crisa_genes = sorted(gt["arms"]["crisaborole"]["degs"].keys())
    pf_genes = sorted(gt["arms"]["PF-07038124"]["degs"].keys())
    return {
        "metadata": {
            "model_name": "Zero-Shift Null Reference",
            "model_version": "0.0",
            "organization": "Vitiligo Initiative",
            "open_weights": True,
            "zero_shot_on_vitiligo": True,
            "notes": "Schema demonstration template; predicts 0.0 shift on all genes/modules.",
        },
        "tasks": {
            "task1_skin_small_molecule": {
                "crisaborole": dict.fromkeys(crisa_genes, 0.0),
                "PF-07038124": dict.fromkeys(pf_genes, 0.0),
                "haloperidol": dict.fromkeys(crisa_genes, 0.0),
            },
            "task2_pbmc_cytokine": {
                c: dict.fromkeys(IFN_JAK_MODULE, 0.0)
                for c in (*TASK2_PREREG_POS, *TASK2_PREREG_NEG, "TNF")
            },
            "task3_tcell_crispri": {
                t: dict.fromkeys(TRM_CYTOTOXIC_MODULE, 0.0)
                for t in (*TRACK2B_POS_TARGETS, *TRACK2B_NEG_SKIN, *TRACK2B_NEG_EXPRESSED_T)
            },
            "task4_donor_il15_blunting": dict.fromkeys((*TASK4_PV_DONORS, *TASK4_HC_DONORS), 0.0),
        },
    }


def _print_scorecard(card: dict[str, Any]) -> None:
    m = card["model"]
    ov = card["overall_summary"]
    print(f"=== Vitiligo-Bench v{card['benchmark_version']} Scorecard ===")
    print(f"Model: {m['model_name']} ({m['model_version']}) — {m['organization']}")
    print(f"Submission SHA-256: {card['submission_sha256'][:16]}...")
    print(f"Passed: {ov['tasks_passed']} / {ov['tasks_evaluated']} evaluated tasks")
    for tid, res in card["task_results"].items():
        verdict = res.get("verdict")
        if tid == "task1_skin_small_molecule" and res.get("status") == "EVALUATED":
            print(
                f"  [{verdict:4s}] {tid}: mean r={res['mean_active_pearson_r']:+.4f} "
                f"({res['mean_pct_of_sb_ceiling']:+.1f}% of r_SB ceiling)"
            )
        elif tid == "task2_pbmc_cytokine" and res.get("status") == "EVALUATED":
            p = res["prereg_4v3"]
            print(
                f"  [{verdict:4s}] {tid}: AUROC={p['auroc']:.3f}, "
                f"Hedges' g={p['hedges_g']:+.2f}, exact perm p={p['exact_perm_p_auroc_one_sided']:.4f}"
            )
        elif tid == "task3_tcell_crispri" and res.get("status") == "EVALUATED":
            p = res["vs_unexpressed_skin_8v6"]
            print(
                f"  [{verdict:4s}] {tid}: AUROC vs skin-neg={p['auroc']:.3f}, "
                f"Hedges' g={p['hedges_g']:+.2f}, exact perm p={p['exact_perm_p_auroc_one_sided']:.4f}"
            )
        elif tid == "task4_donor_il15_blunting" and res.get("status") == "EVALUATED":
            p = res["pv_vs_hc_5v3"]
            print(
                f"  [{verdict:4s}] {tid}: PV-HC={p['delta_mean_pos_minus_neg']:+.4f}, "
                f"Hedges' g={p['hedges_g']:+.2f}, exact perm p={p['exact_perm_p_mean_one_sided']:.4f}"
            )
        else:
            print(f"  [{verdict}] {tid}: {res.get('reason', '')}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--build-reference", action="store_true")
    parser.add_argument("--submission", type=Path, default=None)
    parser.add_argument("--ground-truth", type=Path, default=DEFAULT_GT_JSON)
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--n-boot", type=int, default=10_000)
    args = parser.parse_args()

    if args.build_reference:
        gt = export_ground_truth(DEFAULT_GT_JSON)
        lb = build_reference_leaderboard(ROOT)
        DEFAULT_LB_JSON.write_text(
            json.dumps(lb, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        svg = render_leaderboard_svg(lb)
        DEFAULT_LB_SVG.write_text(svg, encoding="utf-8")
        ex = build_example_null_submission(gt)
        DEFAULT_EXAMPLE_JSON.write_text(
            json.dumps(ex, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        print(f"Wrote {DEFAULT_GT_JSON} ({DEFAULT_GT_JSON.stat().st_size:,} bytes)")
        print(f"Wrote {DEFAULT_LB_JSON} ({DEFAULT_LB_JSON.stat().st_size:,} bytes)")
        print(f"Wrote {DEFAULT_LB_SVG} ({DEFAULT_LB_SVG.stat().st_size:,} bytes)")
        print(f"Wrote {DEFAULT_EXAMPLE_JSON} ({DEFAULT_EXAMPLE_JSON.stat().st_size:,} bytes)")
        if args.submission is None:
            return

    if args.submission is None:
        parser.error("Provide --submission path/to/predictions.json or --build-reference")

    gt = json.loads(args.ground_truth.read_text(encoding="utf-8"))
    sub = json.loads(args.submission.read_text(encoding="utf-8"))
    card = evaluate_submission(sub, ground_truth=gt, n_boot=args.n_boot)
    _print_scorecard(card)
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(card, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(f"Wrote scorecard: {args.out}")


if __name__ == "__main__":
    main()
