"""Evaluate scenario model v0.7 (phototherapy T50 separation) as pre-registered.

Pre-registration: docs/model-v0.7-preregistration.md
Seal:             forecasts/v0.7-preregistration.sha256

Usage:
    python scripts/model/evaluate_v07.py

Runs head-to-head matched v0.2 vs v0.7 fits (draws=1500, tune=2000, chains=4,
target_accept=0.995, random_seed=20261014) across both F-VASI and T-VASI:
  - Full-data fits + posterior summaries (T50, T50_photo, pi, phi, sigma_mu, tau)
  - B1: TRuE-V week-52 Manski bounds check (targets v0.2's 0/8 F-VASI failure)
  - E1: Unseen-trial LOTO across ALL controlled trials (exact conditional-binomial log score)
  - E2: Control-kept LOTO (all controlled trials) + week-24-to-later extrapolation
  - Mechanical pre-registered adoption decision

Writes results to forecasts/v0.7/.
"""

from __future__ import annotations

import json
from dataclasses import asdict
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np

from vitiligo.models.jak_mbma import (
    BoundsCheck,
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
from vitiligo.reports.jak import build_jak_atlas
from vitiligo.reports.jak_arms import harmonize_arms
from vitiligo.storage import init_db

OUT = Path("forecasts/v0.7")
V02_MATCHED = FitSettings(version="v0.2", target_accept=0.995, random_seed=20261014)
V07 = FitSettings(version="v0.7", target_accept=0.995, random_seed=20261014)
TRUE_V_TRIALS = frozenset({"NCT04052425", "NCT04057573"})


def _param_summary(posterior: Posterior) -> dict[str, Any]:
    d = posterior.draws
    routes = list(d["routes"])
    summary: dict[str, Any] = {
        "mu0": asdict(Interval.of(d["mu0"])),
        "sigma_mu": asdict(Interval.of(d["sigma_mu"])),
        "tau": asdict(Interval.of(d["tau"])),
        "pi": asdict(Interval.of(d["pi"])),
        "phi": asdict(Interval.of(d["phi"])),
        "T50": {r: asdict(Interval.of(d["T50"][:, i])) for i, r in enumerate(routes)},
    }
    if "T50_photo" in d:
        summary["T50_photo"] = asdict(Interval.of(d["T50_photo"]))
        if "topical" in routes:
            topical = d["T50"][:, routes.index("topical")]
            summary["p_t50_photo_gt_topical"] = float(np.mean(d["T50_photo"] > topical))
    return summary


def _bounds_summary(checks: list[BoundsCheck]) -> dict[str, Any]:
    informative = [c for c in checks if c.source_id in TRUE_V_TRIALS]
    overshoots = [max(0.0, c.predicted.mean - c.ceiling) for c in informative]
    return {
        "total": len(checks),
        "inside_all": sum(c.inside for c in checks),
        "overlaps_all": sum(c.overlaps for c in checks),
        "informative_total": len(informative),
        "informative_inside": sum(c.inside for c in informative),
        "informative_overlaps": sum(c.overlaps for c in informative),
        "informative_mean_overshoot_pp": round(float(np.mean(overshoots)), 2)
        if overshoots
        else 0.0,
        "informative_max_overshoot_pp": round(float(max(overshoots)), 2) if overshoots else 0.0,
        "checks": [asdict(c) for c in checks],
    }


def main() -> int:
    init_db()
    atlas = build_jak_atlas()
    routes = {s.name: s.routes[0] for s in atlas.agents if len(s.routes) == 1}
    rows = harmonize_arms(atlas)

    OUT.mkdir(parents=True, exist_ok=True)
    report: dict[str, Any] = {
        "evaluated_at": datetime.now(UTC).isoformat(),
        "preregistration": "docs/model-v0.7-preregistration.md",
        "settings": {"v02": asdict(V02_MATCHED), "v07": asdict(V07)},
        "instruments": {},
    }

    for instrument in ("F-VASI", "T-VASI"):
        print(f"\n================ {instrument} ================", flush=True)
        data = build_dataset(rows, instrument, agent_routes=routes)
        controlled = sorted(
            {
                t
                for t in data.trials
                if any(a.source_id == t and not a.active for a in data.arms)
                and any(a.source_id == t and a.active for a in data.arms)
            }
        )
        print(
            f"Dataset: {len(data.trials)} trials ({len(controlled)} controlled), "
            f"{len(data.arms)} arms, {len(data.observations)} obs",
            flush=True,
        )

        # Full-data fits + B1 Manski bounds checks
        post_v02 = fit(data, V02_MATCHED)
        post_v07 = fit(data, V07)
        p02 = _param_summary(post_v02)
        p07 = _param_summary(post_v07)
        print("Full v0.2:", post_v02.diagnostics, "conv:", converged(post_v02), flush=True)
        print("Full v0.7:", post_v07.diagnostics, "conv:", converged(post_v07), flush=True)
        print(
            f"  T50 topical: v0.2={p02['T50']['topical']['median']:.1f}w -> "
            f"v0.7={p07['T50']['topical']['median']:.1f}w | "
            f"T50_photo={p07['T50_photo']['median']:.1f}w | "
            f"pi: v0.2={p02['pi']['median']:.2f} -> v0.7={p07['pi']['median']:.2f}",
            flush=True,
        )
        b02 = _bounds_summary(check_against_bounds(post_v02, rows, instrument))
        b07 = _bounds_summary(check_against_bounds(post_v07, rows, instrument))
        print(
            f"  B1 informative TRuE-V bounds: "
            f"v0.2 {b02['informative_inside']}/{b02['informative_total']} "
            f"(mean overshoot +{b02['informative_mean_overshoot_pp']} pp) | "
            f"v0.7 {b07['informative_inside']}/{b07['informative_total']} "
            f"(mean overshoot +{b07['informative_mean_overshoot_pp']} pp)",
            flush=True,
        )

        # E1: Unseen-trial LOTO across ALL controlled trials
        print(
            f"[{instrument}] Running E1 unseen-trial LOTO (all {len(controlled)} trials)...",
            flush=True,
        )
        e1_v02 = backtest_leave_one_trial_out_unseen(
            rows, instrument, V02_MATCHED, routes, trials=controlled
        )
        e1_v07 = backtest_leave_one_trial_out_unseen(
            rows, instrument, V07, routes, trials=controlled
        )
        print("  E1 v0.2:", e1_v02["overall"], "conv:", e1_v02["all_folds_converged"], flush=True)
        print("  E1 v0.7:", e1_v07["overall"], "conv:", e1_v07["all_folds_converged"], flush=True)

        # E2: Control-kept LOTO + time extrapolation
        print(f"[{instrument}] Running E2 control-kept LOTO + time extrapolation...", flush=True)
        e2_v02 = backtest_leave_one_trial_out(rows, instrument, V02_MATCHED, routes)
        e2_v07 = backtest_leave_one_trial_out(rows, instrument, V07, routes)
        print("  E2 v0.2:", e2_v02["overall"], "conv:", e2_v02["all_folds_converged"], flush=True)
        print("  E2 v0.7:", e2_v07["overall"], "conv:", e2_v07["all_folds_converged"], flush=True)

        time_v02 = backtest_time_extrapolation(rows, instrument, V02_MATCHED, routes)
        time_v07 = backtest_time_extrapolation(rows, instrument, V07, routes)
        print("  Time v0.2:", time_v02["overall"], "conv:", time_v02["converged"], flush=True)
        print("  Time v0.7:", time_v07["overall"], "conv:", time_v07["converged"], flush=True)

        report["instruments"][instrument] = {
            "dataset": data.summary(),
            "full_fit": {
                "v02": {
                    "converged": converged(post_v02),
                    "diagnostics": post_v02.diagnostics,
                    "params": p02,
                },
                "v07": {
                    "converged": converged(post_v07),
                    "diagnostics": post_v07.diagnostics,
                    "params": p07,
                },
            },
            "b1_bounds_check": {"v02": b02, "v07": b07},
            "e1_unseen_loto": {"v02": e1_v02, "v07": e1_v07},
            "e2_control_kept_loto": {"v02": e2_v02, "v07": e2_v07},
            "e2_time_extrapolation": {"v02": time_v02, "v07": time_v07},
        }

    inst = report["instruments"]
    b1_f02 = inst["F-VASI"]["b1_bounds_check"]["v02"]
    b1_f07 = inst["F-VASI"]["b1_bounds_check"]["v07"]
    b1_t07 = inst["T-VASI"]["b1_bounds_check"]["v07"]

    e1_delta_f = (
        inst["F-VASI"]["e1_unseen_loto"]["v07"]["overall"]["log_score_sum"]
        - inst["F-VASI"]["e1_unseen_loto"]["v02"]["overall"]["log_score_sum"]
    )
    e1_delta_t = (
        inst["T-VASI"]["e1_unseen_loto"]["v07"]["overall"]["log_score_sum"]
        - inst["T-VASI"]["e1_unseen_loto"]["v02"]["overall"]["log_score_sum"]
    )
    e2_mae_delta_f = (
        inst["F-VASI"]["e2_control_kept_loto"]["v07"]["overall"]["mean_abs_error_pp"]
        - inst["F-VASI"]["e2_control_kept_loto"]["v02"]["overall"]["mean_abs_error_pp"]
    )
    e2_mae_delta_t = (
        inst["T-VASI"]["e2_control_kept_loto"]["v07"]["overall"]["mean_abs_error_pp"]
        - inst["T-VASI"]["e2_control_kept_loto"]["v02"]["overall"]["mean_abs_error_pp"]
    )
    e2_log_delta_f = (
        inst["F-VASI"]["e2_control_kept_loto"]["v07"]["overall"]["log_score_sum"]
        - inst["F-VASI"]["e2_control_kept_loto"]["v02"]["overall"]["log_score_sum"]
    )
    e2_log_delta_t = (
        inst["T-VASI"]["e2_control_kept_loto"]["v07"]["overall"]["log_score_sum"]
        - inst["T-VASI"]["e2_control_kept_loto"]["v02"]["overall"]["log_score_sum"]
    )
    time_mae_delta_t = (
        inst["T-VASI"]["e2_time_extrapolation"]["v07"]["overall"]["mean_abs_error_pp"]
        - inst["T-VASI"]["e2_time_extrapolation"]["v02"]["overall"]["mean_abs_error_pp"]
    )

    criteria = {
        "a_b1_bounds_fixed_ge_6_of_8_fvasi_and_8_of_8_tvasi": (
            b1_f07["informative_inside"] >= 6
            and b1_f07["informative_mean_overshoot_pp"] < b1_f02["informative_mean_overshoot_pp"]
            and b1_t07["informative_inside"] == b1_t07["informative_total"]
        ),
        "b_e1_e2_non_degradation": (
            e1_delta_f >= -1.0
            and e1_delta_t >= -1.0
            and inst["F-VASI"]["e2_control_kept_loto"]["v07"]["overall"]["coverage80"] >= 0.75
            and inst["T-VASI"]["e2_control_kept_loto"]["v07"]["overall"]["coverage80"] >= 0.75
            and e2_mae_delta_f <= 0.5
            and e2_mae_delta_t <= 0.5
            and e2_log_delta_f >= -1.0
            and e2_log_delta_t >= -1.0
            and time_mae_delta_t <= 1.0
        ),
        "c_all_v07_fits_converged": all(
            inst[k]["full_fit"]["v07"]["converged"]
            and inst[k]["e1_unseen_loto"]["v07"]["all_folds_converged"]
            and inst[k]["e2_control_kept_loto"]["v07"]["all_folds_converged"]
            and inst[k]["e2_time_extrapolation"]["v07"]["converged"]
            for k in ("F-VASI", "T-VASI")
        ),
    }

    decision = {
        "decided_at": datetime.now(UTC).isoformat(),
        "preregistration": "docs/model-v0.7-preregistration.md",
        "criteria": criteria,
        "adopt_v07": all(criteria.values()),
        "summary": {
            "b1_fvasi_inside_v02": f"{b1_f02['informative_inside']}/{b1_f02['informative_total']}",
            "b1_fvasi_inside_v07": f"{b1_f07['informative_inside']}/{b1_f07['informative_total']}",
            "b1_fvasi_mean_overshoot_v02_pp": b1_f02["informative_mean_overshoot_pp"],
            "b1_fvasi_mean_overshoot_v07_pp": b1_f07["informative_mean_overshoot_pp"],
            "b1_tvasi_inside_v07": f"{b1_t07['informative_inside']}/{b1_t07['informative_total']}",
            "e1_log_score_delta_fvasi": round(e1_delta_f, 4),
            "e1_log_score_delta_tvasi": round(e1_delta_t, 4),
            "e2_mae_delta_pp_fvasi": round(e2_mae_delta_f, 2),
            "e2_mae_delta_pp_tvasi": round(e2_mae_delta_t, 2),
            "e2_log_score_delta_fvasi": round(e2_log_delta_f, 4),
            "e2_log_score_delta_tvasi": round(e2_log_delta_t, 4),
            "time_mae_delta_pp_tvasi": round(time_mae_delta_t, 2),
        },
    }

    (OUT / "evaluation.json").write_text(json.dumps(report, indent=2, default=str) + "\n")
    (OUT / "decision.json").write_text(json.dumps(decision, indent=2, default=str) + "\n")
    print("\n================ DECISION ================", flush=True)
    print(json.dumps(decision, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
