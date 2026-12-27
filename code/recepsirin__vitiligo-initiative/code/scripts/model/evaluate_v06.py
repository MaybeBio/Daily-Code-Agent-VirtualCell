"""Evaluate scenario model v0.6 (baseline severity) as pre-registered.

Pre-registration: docs/model-v0.6-preregistration.md
Seal:             forecasts/v0.6-preregistration.sha256

Usage:
    python scripts/model/evaluate_v06.py

Runs head-to-head matched v0.2 vs v0.6 fits (draws=1500, tune=2000, chains=4,
target_accept=0.995, random_seed=20261014) across both F-VASI and T-VASI:
  - Full-data fits + posterior summaries (psi_base, psi_tx, sigma_mu, tau)
  - Bounds check (TRuE-V week-52 Manski brackets)
  - E1: Unseen-trial LOTO (active + control dropped) on severity-observed trials
  - E2: Control-kept LOTO (all controlled trials) + week-24-to-later extrapolation
  - Mechanical pre-registered adoption decision

Writes results to forecasts/v0.6/.
"""

from __future__ import annotations

import json
from dataclasses import asdict
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np

from vitiligo.models.jak_mbma import (
    FitSettings,
    Interval,
    Posterior,
    backtest_leave_one_trial_out,
    backtest_leave_one_trial_out_unseen,
    backtest_time_extrapolation,
    build_dataset,
    check_against_bounds,
    converged,
    fit,
)
from vitiligo.reports.baseline_severity import (
    extract_baseline_severity,
    summarize_baseline_severity,
)
from vitiligo.reports.jak import build_jak_atlas
from vitiligo.reports.jak_arms import harmonize_arms
from vitiligo.storage import init_db

OUT = Path("forecasts/v0.6")
V02_MATCHED = FitSettings(version="v0.2", target_accept=0.995, random_seed=20261014)
V06 = FitSettings(version="v0.6", target_accept=0.995, random_seed=20261014)


def _param_summary(posterior: Posterior) -> dict[str, Any]:
    d = posterior.draws
    summary: dict[str, Any] = {
        "mu0": asdict(Interval.of(d["mu0"])),
        "sigma_mu": asdict(Interval.of(d["sigma_mu"])),
        "tau": asdict(Interval.of(d["tau"])),
        "pi": asdict(Interval.of(d["pi"])),
    }
    routes = list(d["routes"])
    summary["T50"] = {r: asdict(Interval.of(d["T50"][:, i])) for i, r in enumerate(routes)}
    if "psi_base" in d:
        summary["psi_base"] = asdict(Interval.of(d["psi_base"]))
        summary["p_psi_base_gt_0"] = float(np.mean(d["psi_base"] > 0.0))
    if "psi_tx" in d:
        summary["psi_tx"] = asdict(Interval.of(d["psi_tx"]))
        summary["p_psi_tx_gt_0"] = float(np.mean(d["psi_tx"] > 0.0))
    return summary


def main() -> int:
    init_db()
    atlas = build_jak_atlas()
    routes = {s.name: s.routes[0] for s in atlas.agents if len(s.routes) == 1}
    rows = harmonize_arms(atlas)
    sev_records = extract_baseline_severity()
    sev_summary = summarize_baseline_severity(sev_records)

    OUT.mkdir(parents=True, exist_ok=True)
    report: dict[str, Any] = {
        "evaluated_at": datetime.now(UTC).isoformat(),
        "preregistration": "docs/model-v0.6-preregistration.md",
        "settings": {"v02": asdict(V02_MATCHED), "v06": asdict(V06)},
        "baseline_severity_corpus_summary": sev_summary,
        "instruments": {},
    }

    for instrument in ("F-VASI", "T-VASI"):
        print(f"\n================ {instrument} ================", flush=True)
        data = build_dataset(
            rows, instrument, agent_routes=routes, arm_baseline_severity=sev_records
        )
        matched_arms = sum(a.baseline_severity is not None for a in data.arms)
        print(
            f"Dataset: {len(data.trials)} trials, {len(data.arms)} arms "
            f"({matched_arms} with baseline {instrument}), {len(data.observations)} obs",
            flush=True,
        )

        # Full-data fits + bounds checks
        post_v02 = fit(data, V02_MATCHED)
        post_v06 = fit(data, V06)
        print("Full v0.2:", post_v02.diagnostics, "conv:", converged(post_v02), flush=True)
        print("Full v0.6:", post_v06.diagnostics, "conv:", converged(post_v06), flush=True)
        v06_params = _param_summary(post_v06)
        print(
            f"v0.6 slopes: psi_base={v06_params['psi_base']['median']:+.3f} "
            f"[{v06_params['psi_base']['lo95']:+.3f}, {v06_params['psi_base']['hi95']:+.3f}], "
            f"psi_tx={v06_params['psi_tx']['median']:+.3f} "
            f"[{v06_params['psi_tx']['lo95']:+.3f}, {v06_params['psi_tx']['hi95']:+.3f}]",
            flush=True,
        )
        bounds_v02 = check_against_bounds(post_v02, rows, instrument)
        bounds_v06 = check_against_bounds(post_v06, rows, instrument)

        # E1: Unseen-trial LOTO on severity-observed controlled trials
        print(f"[{instrument}] Running E1 unseen-trial LOTO (v0.2 vs v0.6)...", flush=True)
        e1_v02 = backtest_leave_one_trial_out_unseen(
            rows, instrument, V02_MATCHED, routes, arm_baseline_severity=sev_records
        )
        e1_v06 = backtest_leave_one_trial_out_unseen(
            rows, instrument, V06, routes, arm_baseline_severity=sev_records
        )
        print("  E1 v0.2:", e1_v02["overall"], "conv:", e1_v02["all_folds_converged"], flush=True)
        print("  E1 v0.6:", e1_v06["overall"], "conv:", e1_v06["all_folds_converged"], flush=True)

        # E2: Control-kept LOTO (all controlled trials) + time extrapolation
        print(f"[{instrument}] Running E2 control-kept LOTO (v0.2 vs v0.6)...", flush=True)
        e2_v02 = backtest_leave_one_trial_out(
            rows, instrument, V02_MATCHED, routes, arm_baseline_severity=sev_records
        )
        e2_v06 = backtest_leave_one_trial_out(
            rows, instrument, V06, routes, arm_baseline_severity=sev_records
        )
        print("  E2 v0.2:", e2_v02["overall"], "conv:", e2_v02["all_folds_converged"], flush=True)
        print("  E2 v0.6:", e2_v06["overall"], "conv:", e2_v06["all_folds_converged"], flush=True)

        time_v02 = backtest_time_extrapolation(
            rows, instrument, V02_MATCHED, routes, arm_baseline_severity=sev_records
        )
        time_v06 = backtest_time_extrapolation(
            rows, instrument, V06, routes, arm_baseline_severity=sev_records
        )
        print("  Time v0.2:", time_v02["overall"], "conv:", time_v02["converged"], flush=True)
        print("  Time v0.6:", time_v06["overall"], "conv:", time_v06["converged"], flush=True)

        report["instruments"][instrument] = {
            "dataset": {
                **data.summary(),
                "arms_with_baseline_severity": matched_arms,
                "arms_detail": [asdict(a) for a in data.arms],
            },
            "full_fit": {
                "v02": {
                    "converged": converged(post_v02),
                    "diagnostics": post_v02.diagnostics,
                    "params": _param_summary(post_v02),
                },
                "v06": {
                    "converged": converged(post_v06),
                    "diagnostics": post_v06.diagnostics,
                    "params": v06_params,
                },
            },
            "bounds_check": {
                "v02": {
                    "total": len(bounds_v02),
                    "inside": sum(c.inside for c in bounds_v02),
                    "overlaps": sum(c.overlaps for c in bounds_v02),
                    "checks": [asdict(c) for c in bounds_v02],
                },
                "v06": {
                    "total": len(bounds_v06),
                    "inside": sum(c.inside for c in bounds_v06),
                    "overlaps": sum(c.overlaps for c in bounds_v06),
                    "checks": [asdict(c) for c in bounds_v06],
                },
            },
            "e1_unseen_loto": {"v02": e1_v02, "v06": e1_v06},
            "e2_control_kept_loto": {"v02": e2_v02, "v06": e2_v06},
            "e2_time_extrapolation": {"v02": time_v02, "v06": time_v06},
        }

    # Mechanical pre-registered adoption decision
    inst = report["instruments"]
    e1_delta_f = (
        inst["F-VASI"]["e1_unseen_loto"]["v06"]["overall"]["log_score_sum"]
        - inst["F-VASI"]["e1_unseen_loto"]["v02"]["overall"]["log_score_sum"]
    )
    e1_delta_t = (
        inst["T-VASI"]["e1_unseen_loto"]["v06"]["overall"]["log_score_sum"]
        - inst["T-VASI"]["e1_unseen_loto"]["v02"]["overall"]["log_score_sum"]
    )
    e1_delta_total = e1_delta_f + e1_delta_t

    e2_mae_delta_f = (
        inst["F-VASI"]["e2_control_kept_loto"]["v06"]["overall"]["mean_abs_error_pp"]
        - inst["F-VASI"]["e2_control_kept_loto"]["v02"]["overall"]["mean_abs_error_pp"]
    )
    e2_mae_delta_t = (
        inst["T-VASI"]["e2_control_kept_loto"]["v06"]["overall"]["mean_abs_error_pp"]
        - inst["T-VASI"]["e2_control_kept_loto"]["v02"]["overall"]["mean_abs_error_pp"]
    )
    e2_log_delta_f = (
        inst["F-VASI"]["e2_control_kept_loto"]["v06"]["overall"]["log_score_sum"]
        - inst["F-VASI"]["e2_control_kept_loto"]["v02"]["overall"]["log_score_sum"]
    )
    e2_log_delta_t = (
        inst["T-VASI"]["e2_control_kept_loto"]["v06"]["overall"]["log_score_sum"]
        - inst["T-VASI"]["e2_control_kept_loto"]["v02"]["overall"]["log_score_sum"]
    )

    criteria = {
        "a_e1_beats_v02_both_instruments_and_gain_ge_2_nats": (
            e1_delta_f > 0.0 and e1_delta_t > 0.0 and e1_delta_total >= 2.0
        ),
        "b_e2_cov80_ge_0.75_and_non_degradation": (
            inst["F-VASI"]["e2_control_kept_loto"]["v06"]["overall"]["coverage80"] >= 0.75
            and inst["T-VASI"]["e2_control_kept_loto"]["v06"]["overall"]["coverage80"] >= 0.75
            and e2_mae_delta_f <= 0.5
            and e2_mae_delta_t <= 0.5
            and e2_log_delta_f >= -1.0
            and e2_log_delta_t >= -1.0
        ),
        "c_all_v06_fits_converged": all(
            inst[k]["full_fit"]["v06"]["converged"]
            and inst[k]["e1_unseen_loto"]["v06"]["all_folds_converged"]
            and inst[k]["e2_control_kept_loto"]["v06"]["all_folds_converged"]
            and inst[k]["e2_time_extrapolation"]["v06"]["converged"]
            for k in ("F-VASI", "T-VASI")
        ),
    }

    decision = {
        "decided_at": datetime.now(UTC).isoformat(),
        "preregistration": "docs/model-v0.6-preregistration.md",
        "criteria": criteria,
        "adopt_v06": all(criteria.values()),
        "summary": {
            "e1_log_score_delta_fvasi": round(e1_delta_f, 4),
            "e1_log_score_delta_tvasi": round(e1_delta_t, 4),
            "e1_log_score_delta_combined": round(e1_delta_total, 4),
            "e2_mae_delta_pp_fvasi": round(e2_mae_delta_f, 2),
            "e2_mae_delta_pp_tvasi": round(e2_mae_delta_t, 2),
            "e2_log_score_delta_fvasi": round(e2_log_delta_f, 4),
            "e2_log_score_delta_tvasi": round(e2_log_delta_t, 4),
        },
    }

    (OUT / "evaluation.json").write_text(json.dumps(report, indent=2, default=str) + "\n")
    (OUT / "decision.json").write_text(json.dumps(decision, indent=2, default=str) + "\n")
    print("\n================ DECISION ================", flush=True)
    print(json.dumps(decision, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
