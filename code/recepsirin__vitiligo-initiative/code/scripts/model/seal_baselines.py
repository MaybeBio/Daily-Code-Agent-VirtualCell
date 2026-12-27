"""Seal prospective simple baselines (`baseline-pooled`, `baseline-effect`) for Roadmap 0.1.

    python scripts/model/seal_baselines.py

Seals both NumPy-only log-odds baselines for all 9 genuinely unreported targets
(the 7 PREREGISTERED_COMPARISON targets + 2 China Phase 3 NCT07865312 targets)
using the exact curated arm table (`model_inputs_v03(with_toplines=True, with_papers=True)`),
recording the committed git SHA and deterministic predictive draws in `.npz` + `.json`.

Writes:
  forecasts/baseline-pooled/
  forecasts/baseline-effect/
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict
from pathlib import Path
from typing import Any

import numpy as np

from vitiligo import __version__
from vitiligo.cli import model_inputs_v03
from vitiligo.discovery.forecasts import ForecastTarget, committed_code, write_forecast
from vitiligo.models.baseline import (
    interval_summary,
    prospective_effect_draws,
    prospective_pooled_draws,
)

PREREG = "docs/baseline-prospective-preregistration.md"
SEED = 20261204
N_DRAWS = 6000

# Existing sealed v0.5 target records for the 9 genuinely unreported targets as of 2026-12-04.
# STOP-V1/V2 (NCT06113445/NCT06113471) already published on 2026-11-02 and are excluded.
SOURCE_TARGET_DIRS = (
    Path("forecasts/v0.5/forecasts"),
    Path("forecasts/2026-10-22-new-trials/v0.5"),
)

PUBLIC_RESULTS_CHECK = (
    "Verified 2026-12-04 via ClinicalTrials.gov API (`vitiligo discover check-forecasts`) "
    "and web search: NCT06548360 (TRuE-VIP1), NCT06804811 (pediatric ruxolitinib), "
    "NCT07865312 (China povorcitinib phase 3, est. primary completion 2028-05), "
    "NCT05583526 (Tranquillo week-24 F-VASI75/T-VASI50), and NCT06072183 (Tranquillo 2 "
    "50 mg week-52 F-VASI75/T-VASI50) have no posted ClinicalTrials.gov results or public "
    "exact responder numbers for these targets. STOP-V1/V2 (published 2026-11-02) are excluded."
)


def load_pending_targets() -> list[tuple[ForecastTarget, str | None]]:
    """Read the exact locked Target definitions from the pending v0.5 sealed records."""
    targets: list[tuple[ForecastTarget, str | None]] = []
    for folder in SOURCE_TARGET_DIRS:
        for path in sorted(folder.glob("*.json")):
            rec = json.loads(path.read_text(encoding="utf-8"))
            t = dict(rec["target"])
            t.pop("key", None)
            t["assumptions"] = tuple(t.get("assumptions") or ())
            targets.append((ForecastTarget(**t), rec.get("registry_last_update")))
    return targets


def _rows_sha256(rows: list[Any]) -> str:
    payload = json.dumps([asdict(r) for r in rows], sort_keys=True, default=str).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def main() -> None:
    code = committed_code()
    rows, routes, _phase3 = model_inputs_v03(with_toplines=True, with_papers=True)
    # Include ruxolitinib/upadacitinib/povorcitinib canonical routes when atlas has multi-route entries
    canonical_routes = {
        "ruxolitinib": "topical",
        "ritlecitinib": "oral",
        "upadacitinib": "oral",
        "povorcitinib": "oral",
        **routes,
    }
    data_sha = _rows_sha256(rows)
    targets = load_pending_targets()

    for model_name, out_dir in (
        ("baseline-pooled", Path("forecasts/baseline-pooled")),
        ("baseline-effect", Path("forecasts/baseline-effect")),
    ):
        for idx, (target, reg_update) in enumerate(targets):
            rng = np.random.default_rng(SEED + idx)
            route = canonical_routes.get(target.agent)
            if model_name == "baseline-pooled":
                p_active, p_control, meta = prospective_pooled_draws(
                    rows,
                    instrument=target.instrument,
                    route=route,
                    threshold=target.threshold,
                    week=target.week,
                    exclude_trial=target.trial,
                    agent_routes=canonical_routes,
                    rng=rng,
                    n_draws=N_DRAWS,
                )
            else:
                p_active, p_control, meta = prospective_effect_draws(
                    rows,
                    instrument=target.instrument,
                    route=route,
                    threshold=target.threshold,
                    week=target.week,
                    exclude_trial=target.trial,
                    agent_routes=canonical_routes,
                    rng=rng,
                    n_draws=N_DRAWS,
                )

            summary = {
                "p_active": interval_summary(p_active),
                "p_control": interval_summary(p_control),
                "difference": interval_summary(p_active - p_control),
                "p_active_beats_control": float(np.mean(p_active > p_control)),
                "extrapolation": [
                    f"simple log-odds baseline ({model_name}): no dose-response, time-course, or agent hierarchy",
                    f"pools: {json.dumps(meta, sort_keys=True)}",
                ],
            }
            write_forecast(
                target,
                summary,
                p_active,
                p_control,
                out_dir,
                context={
                    "engine_version": __version__,
                    "model": model_name,
                    "baseline_meta": meta,
                    "seed": SEED + idx,
                    "n_draws": N_DRAWS,
                    "data_sha256": data_sha,
                    "preregistration": PREREG,
                    "registry_last_update": reg_update,
                    "public_results_check": PUBLIC_RESULTS_CHECK,
                    "code": code,
                    "disclaimer": "Research baseline forecast; not medical advice. No results for this target existed when sealed.",
                },
            )
            a, c = summary["p_active"], summary["p_control"]
            print(
                f"sealed {model_name:15s} {target.key}: "
                f"active {100 * a['median']:5.1f}% (80%: {100 * a['lo80']:4.1f}-{100 * a['hi80']:4.1f}) "
                f"vs control {100 * c['median']:4.1f}% | {meta}",
                flush=True,
            )


if __name__ == "__main__":
    main()
