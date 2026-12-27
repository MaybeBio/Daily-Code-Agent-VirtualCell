"""Unit tests for vitiligo-bench (vitiligo.cellgemma.leaderboard)."""

from __future__ import annotations

import json
import xml.etree.ElementTree as ET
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
    TASK2_PREREG_NEG,
    TASK2_PREREG_POS,
    TASK4_HC_DONORS,
    TASK4_PV_DONORS,
    evaluate_submission,
)

ROOT = Path(__file__).resolve().parent.parent.parent
GT_PATH = ROOT / "docs" / "benchmark" / "gse272551-deg-ground-truth.json"
LB_PATH = ROOT / "docs" / "benchmark" / "vitiligo-bench-leaderboard.json"
SVG_PATH = ROOT / "docs" / "benchmark" / "fig_vitiligo_bench_leaderboard.svg"
EXAMPLE_PATH = ROOT / "docs" / "benchmark" / "example-null-submission.json"


def _load_gt() -> dict[str, Any]:
    loaded: dict[str, Any] = json.loads(GT_PATH.read_text(encoding="utf-8"))
    return loaded


def test_committed_benchmark_artifacts_and_null_submission_fail_honestly() -> None:
    """Committed ground truth, leaderboard, SVG, and example null template are valid."""
    assert GT_PATH.is_file()
    assert LB_PATH.is_file()
    assert SVG_PATH.is_file()
    assert EXAMPLE_PATH.is_file()

    gt = _load_gt()
    assert gt["arms"]["crisaborole"]["n_degs"] == 298
    assert gt["arms"]["PF-07038124"]["n_degs"] == 410

    lb = json.loads(LB_PATH.read_text(encoding="utf-8"))
    assert len(lb["tasks"]["task1_skin_small_molecule"]) == 6
    assert lb["tasks"]["task1_skin_small_molecule"][0]["verdict"] == "CEILING"

    root_svg = ET.parse(SVG_PATH).getroot()
    assert root_svg.tag.endswith("svg")

    null_sub = json.loads(EXAMPLE_PATH.read_text(encoding="utf-8"))
    card = evaluate_submission(null_sub, ground_truth=gt, n_boot=500)
    assert card["overall_summary"]["tasks_evaluated"] == 4
    assert card["overall_summary"]["tasks_passed"] == 0
    assert card["causal_ladder_tier"] == "strictly_below_perturbation_in_vitro"


def test_oracle_submission_passes_all_four_tasks_with_exact_ceilings() -> None:
    """An oracle submission clears every pre-registered pass gate across all 4 tasks."""
    gt = _load_gt()
    crisa_gt = {g: float(d["log2fc"]) for g, d in gt["arms"]["crisaborole"]["degs"].items()}
    pf_gt = {g: float(d["log2fc"]) for g, d in gt["arms"]["PF-07038124"]["degs"].items()}

    sub: dict[str, Any] = {
        "metadata": {
            "model_name": "Synthetic Oracle",
            "model_version": "1.0",
            "organization": "Unit Test",
            "open_weights": True,
            "zero_shot_on_vitiligo": True,
        },
        "tasks": {
            "task1_skin_small_molecule": {
                "crisaborole": crisa_gt,
                "PF-07038124": pf_gt,
                # Independent zero/tiny noise on negative control haloperidol
                "haloperidol": {g: (0.01 if i % 2 == 0 else -0.01) for i, g in enumerate(crisa_gt)},
            },
            "task2_pbmc_cytokine": {
                **{
                    c: dict.fromkeys(IFN_JAK_MODULE, 1.0 + 0.05 * i)
                    for i, c in enumerate(TASK2_PREREG_POS)
                },
                **{
                    c: dict.fromkeys(IFN_JAK_MODULE, 0.1 + 0.02 * i)
                    for i, c in enumerate(TASK2_PREREG_NEG)
                },
                "TNF": dict.fromkeys(IFN_JAK_MODULE, 0.05),
            },
            "task3_tcell_crispri": {
                **{
                    t: dict.fromkeys(TRM_CYTOTOXIC_MODULE, -0.35 - 0.01 * i)
                    for i, t in enumerate(TRACK2B_POS_TARGETS)
                },
                **{
                    t: dict.fromkeys(TRM_CYTOTOXIC_MODULE, 0.01 * i)
                    for i, t in enumerate(TRACK2B_NEG_SKIN)
                },
                **{
                    t: dict.fromkeys(TRM_CYTOTOXIC_MODULE, 0.01 * i)
                    for i, t in enumerate(TRACK2B_NEG_EXPRESSED_T)
                },
            },
            "task4_donor_il15_blunting": {
                **{d: 0.01 + 0.005 * i for i, d in enumerate(TASK4_PV_DONORS)},
                **{d: 0.20 + 0.01 * i for i, d in enumerate(TASK4_HC_DONORS)},
            },
        },
    }
    card = evaluate_submission(sub, ground_truth=gt, n_boot=500)
    assert card["overall_summary"]["tasks_passed"] == 4
    t1 = card["task_results"]["task1_skin_small_molecule"]
    assert t1["verdict"] == "PASS"
    assert t1["mean_active_pearson_r"] == 1.0
    assert t1["negative_control_haloperidol"]["passes_specificity_margin"] is True
    assert card["task_results"]["task2_pbmc_cytokine"]["prereg_4v3"]["auroc"] == 1.0
    assert card["task_results"]["task3_tcell_crispri"]["vs_unexpressed_skin_8v6"]["auroc"] == 1.0
    assert (
        card["task_results"]["task4_donor_il15_blunting"]["pv_vs_hc_5v3"][
            "exact_perm_p_mean_one_sided"
        ]
        < 0.02
    )


def test_anti_cheating_haloperidol_and_lineage_regression_traps() -> None:
    """Non-specific drug prior cheating (Task 1) and skin-control lineage regression (Task 3) FAIL."""
    gt = _load_gt()
    crisa_gt = {g: float(d["log2fc"]) for g, d in gt["arms"]["crisaborole"]["degs"].items()}
    pf_gt = {g: float(d["log2fc"]) for g, d in gt["arms"]["PF-07038124"]["degs"].items()}

    sub: dict[str, Any] = {
        "metadata": {"model_name": "Trap Model"},
        "tasks": {
            # Cheats by returning the exact same crisaborole vector for off-target haloperidol!
            "task1_skin_small_molecule": {
                "crisaborole": crisa_gt,
                "PF-07038124": pf_gt,
                "haloperidol": crisa_gt,
            },
            # Lineage regression: knocks down unexpressed skin genes just as strongly as JAK1/STAT1!
            "task3_tcell_crispri": {
                **dict.fromkeys(TRACK2B_POS_TARGETS, -0.25),
                **dict.fromkeys(TRACK2B_NEG_SKIN, -0.26),
                **dict.fromkeys(TRACK2B_NEG_EXPRESSED_T, 0.0),
            },
        },
    }
    card = evaluate_submission(sub, ground_truth=gt, n_boot=500)
    t1 = card["task_results"]["task1_skin_small_molecule"]
    assert t1["verdict"] == "FAIL"
    assert t1["negative_control_haloperidol"]["passes_specificity_margin"] is False

    t3 = card["task_results"]["task3_tcell_crispri"]
    assert t3["verdict"] == "FAIL"
    assert t3["vs_unexpressed_skin_8v6"]["auroc"] == 0.0
