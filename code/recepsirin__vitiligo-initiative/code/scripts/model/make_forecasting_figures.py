"""Generate publication-quality vector SVG figures for docs/forecasting-preprint-draft.md.

Reads strictly from committed result JSON files under ``forecasts/`` (zero hardcoded
model numbers) and writes three vector SVG figures to ``docs/figures/forecasting/``:
  1. fig1_oral_phase3_forecast_vs_observed.svg — Oral Phase 3 calibration (v0.2, v0.4, v0.5)
  2. fig2_preregistered_model_timeline.svg     — Pre-registered challenger ledger (v0.3-v0.8)
  3. fig3_voi_ranking_mc.svg                   — Value-of-information ranking + 6-seed MC ranges

Usage:
    python scripts/model/make_forecasting_figures.py
"""

from __future__ import annotations

import html
import json
import math
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent.parent
FORECASTS = ROOT / "forecasts"
OUT_DIR = ROOT / "docs" / "figures" / "forecasting"

FONT = "system-ui, -apple-system, 'Segoe UI', Helvetica, Arial, sans-serif"

# Clean accessible scientific palette (Okabe-Ito inspired)
C_BG = "#ffffff"
C_GRID = "#e5e7eb"
C_AXIS = "#374151"
C_TEXT = "#111827"
C_MUTED = "#6b7280"
C_V02 = "#2563eb"  # blue
C_V04 = "#d97706"  # amber
C_V05 = "#059669"  # emerald/teal
C_OBS = "#111827"  # near-black
C_FAIL = "#dc2626"  # red
C_HIGHLIGHT = "#ecfdf5"


def _scale_x(val: float, x0: float, xmax: float, pw: float) -> float:
    return x0 + min(max(val, 0.0), xmax) / xmax * pw


def _esc(text: str) -> str:
    return html.escape(text, quote=True)


def _svg_open(w: int, h: int, title: str) -> list[str]:
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" '
        f'role="img" aria-label="{_esc(title)}">',
        f"<title>{_esc(title)}</title>",
        "<style>",
        f"  text {{ font-family: {FONT}; fill: {C_TEXT}; }}",
        f"  .muted {{ fill: {C_MUTED}; }}",
        f"  .axis {{ stroke: {C_AXIS}; stroke-width: 1.2; }}",
        f"  .grid {{ stroke: {C_GRID}; stroke-width: 1; }}",
        "</style>",
        f'<rect width="{w}" height="{h}" fill="{C_BG}" />',
    ]


def _load_json(rel: str) -> dict[str, Any]:
    data: dict[str, Any] = json.loads((FORECASTS / rel).read_text(encoding="utf-8"))
    return data


def _stopv_sealed_delta(povo: dict[str, Any]) -> float:
    """Compute exact 1:1 allocation sealed STOP-V T-VASI50 log-score gain (v0.5 - v0.2)."""
    trials = ("NCT06113445 (STOP-V1)", "NCT06113471 (STOP-V2)")
    s5 = sum(
        povo["models"]["v0.5"]["T-VASI"]["trials"][t]["log_score_by_allocation"]["1:1"]["log_score"]
        for t in trials
    )
    s2 = sum(
        povo["models"]["v0.2"]["T-VASI"]["trials"][t]["log_score_by_allocation"]["1:1"]["log_score"]
        for t in trials
    )
    return float(s5 - s2)


def make_fig1() -> Path:
    """Figure 1: Forecast vs Observed across Oral Phase 3 Programs (v0.2, v0.4, v0.5)."""
    lopo4 = _load_json("v0.4/lopo.json")
    lopo5 = _load_json("v0.5/lopo.json")
    povo = _load_json("povorcitinib-phase3/check.json")
    stopv_delta = _stopv_sealed_delta(povo)

    # Map v0.2 sealed predictions for ritlecitinib & upadacitinib
    v02_files = {
        ("NCT05583526", "F-VASI"): "2026-10-14-tranquillo/tranquillo-fvasi75-w52-primary.json",
        ("NCT05583526", "T-VASI"): "2026-10-14-tranquillo/tranquillo-tvasi50-w52-us-coprimary.json",
        ("NCT06072183", "F-VASI"): (
            "2026-10-14-auto/nct06072183-arm-1-ritlecitinib-100-milligrams-mg-100mg-f-vasi75-wk52.json"
        ),
        ("NCT06072183", "T-VASI"): (
            "2026-10-14-auto/nct06072183-arm-1-ritlecitinib-100-milligrams-mg-100mg-t-vasi50-wk52.json"
        ),
        ("NCT06118411-S1", "F-VASI"): (
            "2026-10-14-auto/nct06118411-study-1-period-a-group-1-15mg-f-vasi75-wk48.json"
        ),
        ("NCT06118411-S1", "T-VASI"): (
            "2026-10-14-auto/nct06118411-study-1-period-a-group-1-15mg-t-vasi50-wk48.json"
        ),
        ("NCT06118411-S2", "F-VASI"): (
            "2026-10-14-auto/nct06118411-study-2-period-a-group-1-15mg-f-vasi75-wk48.json"
        ),
        ("NCT06118411-S2", "T-VASI"): (
            "2026-10-14-auto/nct06118411-study-2-period-a-group-1-15mg-t-vasi50-wk48.json"
        ),
    }
    v02_map = {k: _load_json(path)["prediction"] for k, path in v02_files.items()}
    p4_map = {(p["trial"], p["instrument"]): p for p in lopo4["pairs"]}
    p5_map = {(p["trial"], p["instrument"]): p for p in lopo5["pairs"]}

    def _build_rows(inst: str) -> list[dict[str, Any]]:
        rows: list[dict[str, Any]] = []
        specs = [
            ("Tranquillo 50 mg (wk 52)", "NCT05583526", False),
            ("Tranquillo 2 100 mg (wk 52)", "NCT06072183", False),
            ("Viti-Up Study 1 15 mg (wk 48)", "NCT06118411-S1", False),
            ("Viti-Up Study 2 15 mg (wk 48)", "NCT06118411-S2", False),
        ]
        for label, key, sealed in specs:
            obs = p4_map[(key, inst)]["observed"]
            rows.append(
                {
                    "label": label,
                    "sealed": sealed,
                    "obs_act": obs["responders_active"] / obs["n_active"],
                    "obs_ctrl": obs["responders_control"] / obs["n_control"],
                    "v02_act": v02_map[(key, inst)]["p_active"],
                    "v02_ctrl": v02_map[(key, inst)]["p_control"],
                    "v04_act": p4_map[(key, inst)]["v04"]["active"],
                    "v04_ctrl": p4_map[(key, inst)]["v04"]["control"],
                    "v05_act": p5_map[(key, inst)]["v05"]["active"],
                    "v05_ctrl": p5_map[(key, inst)]["v05"]["control"],
                }
            )
        obs_key = "observed_f_vasi75" if inst == "F-VASI" else "observed_t_vasi50"
        is_sealed_tvasi = inst == "T-VASI"
        for short, full in [
            ("STOP-V1 30 mg (wk 52)", "NCT06113445 (STOP-V1)"),
            ("STOP-V2 30 mg (wk 52)", "NCT06113471 (STOP-V2)"),
        ]:
            obs_p = povo[obs_key][full]
            rows.append(
                {
                    "label": short,
                    "sealed": is_sealed_tvasi,
                    "obs_act": obs_p["active"],
                    "obs_ctrl": obs_p["control"],
                    "v02_act": povo["models"]["v0.2"][inst]["active"],
                    "v02_ctrl": povo["models"]["v0.2"][inst]["control"],
                    "v04_act": povo["models"]["v0.4"][inst]["active"],
                    "v04_ctrl": povo["models"]["v0.4"][inst]["control"],
                    "v05_act": povo["models"]["v0.5"][inst]["active"],
                    "v05_ctrl": povo["models"]["v0.5"][inst]["control"],
                }
            )
        return rows

    w, h = 1160, 646
    lines = _svg_open(w, h, "Figure 1: Oral Phase 3 Forecast vs Observed Responder Rates")
    lines.append(
        '<text x="24" y="34" font-size="18" font-weight="700">'
        "Figure 1. Oral Phase 3 Calibration: v0.2 Default vs. v0.4 &amp; v0.5 Challengers"
        "</text>"
    )
    lines.append(
        '<text x="24" y="54" font-size="11.8" class="muted">'
        "Medians and 80% predictive intervals (active solid circles, placebo hollow circles) vs. observed trial rates (black diamonds)."
        "</text>"
    )
    lines.append(
        '<text x="24" y="70" font-size="11.8" class="muted">'
        f"Green highlight = prospectively sealed STOP-V T-VASI50 test (resolved 2026-11-02; v0.5 beat v0.2 by +{stopv_delta:.2f} nats)."
        "</text>"
    )

    # Legend
    lx, ly = 24, 96
    legend_items = [
        (C_V02, "v0.2 (default)", 165),
        (C_V04, "v0.4 (LOPO / out-of-sample)", 225),
        (C_V05, "v0.5 (LOPO / sealed winner)", 225),
    ]
    for color, text, step_w in legend_items:
        lines.append(
            f'<line x1="{lx}" y1="{ly - 4}" x2="{lx + 22}" y2="{ly - 4}" stroke="{color}" stroke-width="2.5"/>'
        )
        lines.append(f'<circle cx="{lx + 11}" cy="{ly - 4}" r="4" fill="{color}"/>')
        lines.append(f'<text x="{lx + 28}" y="{ly}" font-size="11.5">{_esc(text)}</text>')
        lx += step_w
    lines.append(
        f'<polygon points="{lx},{ly - 9} {lx + 5},{ly - 4} {lx},{ly + 1} {lx - 5},{ly - 4}" fill="{C_OBS}"/>'
    )
    lines.append(f'<text x="{lx + 11}" y="{ly}" font-size="11.5">Observed active</text>')
    lx += 135
    lines.append(
        f'<polygon points="{lx},{ly - 9} {lx + 5},{ly - 4} {lx},{ly + 1} {lx - 5},{ly - 4}" '
        f'fill="#ffffff" stroke="{C_OBS}" stroke-width="1.8"/>'
    )
    lines.append(f'<text x="{lx + 11}" y="{ly}" font-size="11.5">Observed placebo</text>')

    panels = [
        ("A. Facial Response (F-VASI75)", _build_rows("F-VASI"), 225, 650, 1.0),
        ("B. Whole-Body Response (T-VASI50)", _build_rows("T-VASI"), 705, 1130, 0.80),
    ]
    top_y = 138
    row_h = 74

    for title, rows, x0, x1, xmax in panels:
        pw = x1 - x0
        lines.append(
            f'<text x="{x0}" y="{top_y - 14}" font-size="13.5" font-weight="700">{_esc(title)}</text>'
        )
        # Vertical gridlines
        step = 0.2
        tick = 0.0
        while tick <= xmax + 1e-9:
            gx = x0 + (tick / xmax) * pw
            lines.append(
                f'<line x1="{gx:.1f}" y1="{top_y}" x2="{gx:.1f}" y2="{top_y + len(rows) * row_h}" class="grid"/>'
            )
            lines.append(
                f'<text x="{gx:.1f}" y="{top_y + len(rows) * row_h + 18}" text-anchor="middle" font-size="11" class="muted">'
                f"{round(tick * 100)}%</text>"
            )
            tick += step

        for idx, row in enumerate(rows):
            ry = top_y + idx * row_h
            if row["sealed"]:
                lines.append(
                    f'<rect x="{x0 - 4}" y="{ry + 2}" width="{pw + 8}" height="{row_h - 4}" '
                    f'fill="{C_HIGHLIGHT}" stroke="#a7f3d0" stroke-width="1" rx="4"/>'
                )
                lines.append(
                    f'<text x="{x1 - 6}" y="{ry + 15}" text-anchor="end" font-size="9.8" '
                    f'font-weight="700" fill="{C_V05}">★ SEALED</text>'
                )
            lines.append(
                f'<line x1="{x0}" y1="{ry + row_h}" x2="{x1}" y2="{ry + row_h}" stroke="#f3f4f6" stroke-width="1"/>'
            )
            if x0 < 300:
                lines.append(
                    f'<text x="{x0 - 12}" y="{ry + 38}" text-anchor="end" font-size="11.5" '
                    f'font-weight="{"700" if row["sealed"] else "500"}">{_esc(row["label"])}</text>'
                )

            # Plot v0.2, v0.4, v0.5 at vertical offsets
            for dy, col, a_key, c_key in [
                (16, C_V02, "v02_act", "v02_ctrl"),
                (35, C_V04, "v04_act", "v04_ctrl"),
                (54, C_V05, "v05_act", "v05_ctrl"),
            ]:
                # Active interval + median
                act = row[a_key]
                lines.append(
                    f'<line x1="{_scale_x(act["lo80"], x0, xmax, pw):.1f}" y1="{ry + dy}" '
                    f'x2="{_scale_x(act["hi80"], x0, xmax, pw):.1f}" '
                    f'y2="{ry + dy}" stroke="{col}" stroke-width="2.4" stroke-linecap="round"/>'
                )
                lines.append(
                    f'<circle cx="{_scale_x(act["median"], x0, xmax, pw):.1f}" cy="{ry + dy}" r="4.2" fill="{col}"/>'
                )
                # Control interval + hollow median
                ctrl = row[c_key]
                lines.append(
                    f'<line x1="{_scale_x(ctrl["lo80"], x0, xmax, pw):.1f}" y1="{ry + dy}" '
                    f'x2="{_scale_x(ctrl["hi80"], x0, xmax, pw):.1f}" '
                    f'y2="{ry + dy}" stroke="{col}" stroke-width="1.3" stroke-dasharray="3,2"/>'
                )
                lines.append(
                    f'<circle cx="{_scale_x(ctrl["median"], x0, xmax, pw):.1f}" cy="{ry + dy}" r="3.4" '
                    f'fill="#ffffff" stroke="{col}" stroke-width="1.6"/>'
                )

            # Observed active & placebo vertical guide + diamonds across all 3 rows
            ox_a = _scale_x(row["obs_act"], x0, xmax, pw)
            ox_c = _scale_x(row["obs_ctrl"], x0, xmax, pw)
            lines.append(
                f'<line x1="{ox_a:.1f}" y1="{ry + 8}" x2="{ox_a:.1f}" y2="{ry + 62}" '
                f'stroke="{C_OBS}" stroke-width="1.2" stroke-dasharray="2,2" opacity="0.55"/>'
            )
            lines.append(
                f'<polygon points="{ox_a:.1f},{ry + 30} {ox_a + 5.5:.1f},{ry + 35.5} '
                f'{ox_a:.1f},{ry + 41} {ox_a - 5.5:.1f},{ry + 35.5}" fill="{C_OBS}"/>'
            )
            lines.append(
                f'<polygon points="{ox_c:.1f},{ry + 30.5} {ox_c + 5:.1f},{ry + 35.5} '
                f'{ox_c:.1f},{ry + 40.5} {ox_c - 5:.1f},{ry + 35.5}" fill="#ffffff" stroke="{C_OBS}" stroke-width="1.8"/>'
            )

        lines.append(
            f'<line x1="{x0}" y1="{top_y + len(rows) * row_h}" x2="{x1}" y2="{top_y + len(rows) * row_h}" class="axis"/>'
        )
        lines.append(
            f'<text x="{(x0 + x1) / 2:.1f}" y="{top_y + len(rows) * row_h + 38}" text-anchor="middle" '
            f'font-size="11.5" class="muted">Responder Rate (%)</text>'
        )

    lines.append("</svg>")
    out = OUT_DIR / "fig1_oral_phase3_forecast_vs_observed.svg"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


def make_fig2() -> Path:
    """Figure 2: Pre-Registered Model Challengers Timeline & Manski Bounds Progression."""
    e1_v03 = _load_json("v0.3/e1.json")["summary"]
    lopo4 = _load_json("v0.4/lopo.json")["summary"]
    lopo5 = _load_json("v0.5/lopo.json")["summary"]
    povo = _load_json("povorcitinib-phase3/check.json")
    d06 = _load_json("v0.6/decision.json")["summary"]
    d07 = _load_json("v0.7/decision.json")["summary"]
    d08 = _load_json("v0.8/decision.json")["summary"]

    stopv_delta = _stopv_sealed_delta(povo)
    bf = round(math.exp(stopv_delta))
    v02_overshoot = float(d07["b1_fvasi_mean_overshoot_v02_pp"])
    v07_overshoot = float(d07["b1_fvasi_mean_overshoot_v07_pp"])
    v08_overshoot = float(d08["b1_fvasi_mean_overshoot_v08_pp"])
    v07_cut_pct = round((1.0 - v07_overshoot / v02_overshoot) * 100)
    v08_cut_pct = round((1.0 - v08_overshoot / v02_overshoot) * 100)

    # Panel A bars: Δ log score vs v0.2
    bars_a = [
        (
            "v0.3 (Phase-3 structure only, E1)",
            e1_v03["v03_log_score_sum"] - e1_v03["v02_log_score_sum"],
            C_FAIL,
            "Not adopted",
        ),
        (
            "v0.4 (+ oral toplines, LOPO)",
            lopo4["v04_log_score_sum"] - lopo4["v02_log_score_sum"],
            C_V04,
            "Pending (7 targets)",
        ),
        (
            "v0.5 (+ route baselines, LOPO)",
            lopo5["v05_log_score_sum"] - lopo5["v02_log_score_sum"],
            C_V04,
            "Pending (7 targets)",
        ),
        (
            "v0.5 Sealed STOP-V T-VASI50 ★",
            stopv_delta,
            C_V05,
            f"Prospective win (BF≈{bf})",
        ),
        (
            "v0.6 (+ baseline VASI, E1)",
            d06["e1_log_score_delta_combined"],
            C_FAIL,
            "Not adopted",
        ),
        (
            "v0.7 (+ T50_photo, E1 F+T)",
            d07["e1_log_score_delta_fvasi"] + d07["e1_log_score_delta_tvasi"],
            C_FAIL,
            "Not adopted",
        ),
        (
            "v0.8 (+ sat π, E1 F-VASI)",
            d08["e1_log_score_delta_fvasi"],
            C_FAIL,
            "Not qualified",
        ),
        (
            "v0.8 (+ sat π, E1 T-VASI)",
            d08["e1_log_score_delta_tvasi"],
            C_V02,
            "T-VASI gain; F/B1 failed",
        ),
    ]

    # Panel B bars: TRuE-V week-52 facial Manski ceiling overshoot (pp)
    bars_b = [
        (
            "v0.2 Default",
            v02_overshoot,
            f"{d07['b1_fvasi_inside_v02']} F inside · {d07['b1_tvasi_inside_v07']} T inside",
            C_V02,
        ),
        (
            "v0.7 (+ T50_photo)",
            v07_overshoot,
            f"{d07['b1_fvasi_inside_v07']} F inside · {d07['b1_tvasi_inside_v07']} T inside (-{v07_cut_pct}%)",
            C_V04,
        ),
        (
            "v0.8 (+ T50_photo & sat π)",
            v08_overshoot,
            f"{d08['b1_fvasi_inside_v08']} F inside · {d08['b1_tvasi_inside_v08']} T inside (-{v08_cut_pct}%)",
            C_V05,
        ),
    ]

    w, h = 1240, 490
    lines = _svg_open(
        w, h, "Figure 2: Pre-Registered Model Challengers and Manski Bounds Progression"
    )
    lines.append(
        '<text x="24" y="34" font-size="18" font-weight="700">'
        "Figure 2. Pre-Registered Model Evolution (v0.3\u2013v0.8): Log-Score Ledger &amp; Week-52 Extrapolation"
        "</text>"
    )
    lines.append(
        '<text x="24" y="54" font-size="12" class="muted">'
        "Every challenger was SHA-256 pre-registered before fitting; v0.2 stays default pending prospective scoreboard resolution."
        "</text>"
    )

    # Panel A
    ax0, ax1, ay0 = 265, 605, 98
    bar_h = 39
    xmin, xmax = -4.0, 6.0
    zero_x = ax0 + (0.0 - xmin) / (xmax - xmin) * (ax1 - ax0)
    lines.append(
        f'<text x="24" y="{ay0 - 14}" font-size="13.5" font-weight="700">'
        "A. Held-Out &amp; Prospective Δ Log Score vs. v0.2 (nats)</text>"
    )
    for tick in (-4, -2, 0, 2, 4, 6):
        gx = ax0 + (tick - xmin) / (xmax - xmin) * (ax1 - ax0)
        cls = "axis" if tick == 0 else "grid"
        lines.append(
            f'<line x1="{gx:.1f}" y1="{ay0}" x2="{gx:.1f}" y2="{ay0 + len(bars_a) * bar_h}" class="{cls}"/>'
        )
        tick_lbl = "0" if tick == 0 else f"{tick:+d}"
        lines.append(
            f'<text x="{gx:.1f}" y="{ay0 + len(bars_a) * bar_h + 18}" text-anchor="middle" font-size="11" class="muted">'
            f"{tick_lbl}</text>"
        )

    for idx, (label, val, col, note) in enumerate(bars_a):
        by = ay0 + idx * bar_h + 8
        vx = ax0 + (val - xmin) / (xmax - xmin) * (ax1 - ax0)
        bx = min(zero_x, vx)
        bw = max(abs(vx - zero_x), 2.0)
        lines.append(
            f'<text x="{ax0 - 10}" y="{by + 15}" text-anchor="end" font-size="11.5" '
            f'font-weight="{"700" if "★" in label else "500"}">{_esc(label)}</text>'
        )
        lines.append(
            f'<rect x="{bx:.1f}" y="{by}" width="{bw:.1f}" height="22" fill="{col}" rx="3" opacity="0.88"/>'
        )
        tx = vx + 6 if val >= 0 else vx - 6
        anchor = "start" if val >= 0 else "end"
        lines.append(
            f'<text x="{tx:.1f}" y="{by + 15}" text-anchor="{anchor}" font-size="10.8" font-weight="600">'
            f"{val:+.2f}</text>"
        )
        lines.append(
            f'<text x="{ax1 + 14}" y="{by + 15}" font-size="10.6" class="muted">{_esc(note)}</text>'
        )
    lines.append(
        f'<text x="{(ax0 + ax1) / 2:.1f}" y="{ay0 + len(bars_a) * bar_h + 38}" text-anchor="middle" '
        f'font-size="11" class="muted">Δ Log Score (positive favors challenger)</text>'
    )

    # Panel B
    bx0, bx1, by0 = 835, 1185, 134
    b_row = 88
    b_max = 12.0
    lines.append(
        f'<text x="{bx0}" y="{ay0 - 14}" font-size="13.5" font-weight="700">'
        "B. TRuE-V Wk-52 Facial Manski Overshoot</text>"
    )
    for tick in (0, 3, 6, 9, 12):
        gx = bx0 + (tick / b_max) * (bx1 - bx0)
        lines.append(
            f'<line x1="{gx:.1f}" y1="{by0 - 10}" x2="{gx:.1f}" y2="{by0 + len(bars_b) * b_row - 10}" class="grid"/>'
        )
        tick_lbl = "0 pp" if tick == 0 else f"+{tick} pp"
        lines.append(
            f'<text x="{gx:.1f}" y="{by0 + len(bars_b) * b_row + 10}" text-anchor="middle" font-size="11" class="muted">'
            f"{tick_lbl}</text>"
        )
    lines.append(
        f'<line x1="{bx0}" y1="{by0 - 10}" x2="{bx0}" y2="{by0 + len(bars_b) * b_row - 10}" class="axis"/>'
    )

    for idx, (label, val, sub, col) in enumerate(bars_b):
        ry = by0 + idx * b_row
        bw = max((val / b_max) * (bx1 - bx0), 3.0)
        lines.append(
            f'<text x="{bx0 + 4}" y="{ry + 6}" font-size="12" font-weight="700">{_esc(label)}</text>'
        )
        lines.append(
            f'<rect x="{bx0}" y="{ry + 14}" width="{bw:.1f}" height="24" fill="{col}" rx="3" opacity="0.88"/>'
        )
        lines.append(
            f'<text x="{bx0 + bw + 8:.1f}" y="{ry + 31}" font-size="11.5" font-weight="700">+{val:.2f} pp</text>'
        )
        lines.append(
            f'<text x="{bx0 + 4}" y="{ry + 54}" font-size="10.8" class="muted">{_esc(sub)}</text>'
        )

    lines.append(
        f'<text x="{(bx0 + bx1) / 2:.1f}" y="{by0 + len(bars_b) * b_row + 32}" text-anchor="middle" '
        f'font-size="11" class="muted">Mean ceiling overshoot across 8 facial brackets (pp)</text>'
    )
    lines.append("</svg>")
    out = OUT_DIR / "fig2_preregistered_model_timeline.svg"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


def make_fig3() -> Path:
    """Figure 3: Value-of-Information (VoI) Ranking with 6-Seed Monte Carlo Ranges."""
    rank = _load_json("voi/ranking/ranking-2026-10-22.json")
    mc = _load_json("voi/ranking/monte-carlo-2026-10-22.json")

    rank_map = {(it["item"], it["instrument"]): it for it in rank["items"]}
    mc_map = {(it["item"], it["instrument"]): it for it in mc["items"]}

    # Six distinct pending trial groups (STOP-V1 and STOP-V2 have identical registered designs)
    groups = [
        (
            "Ruxolitinib cream, children (NCT06804811)",
            "5 ruxolitinib cream, children (NCT06804811)",
        ),
        ("STOP-V1 / STOP-V2: povorcitinib 30 mg", "1 STOP-V1"),
        (
            "Ruxolitinib cream, children (NCT06548360)",
            "4 ruxolitinib cream, children (NCT06548360)",
        ),
        ("Povorcitinib 30 mg, China (NCT07865312)", "3 povorcitinib China"),
        ("Zasocitinib, 3 doses (NCT07108283)", "7 zasocitinib"),
        ("Tranquillo 2: ritlecitinib 50 mg (NCT06072183)", "6 Tranquillo 2, 50 mg arm"),
    ]

    prior_f = rank_map[("1 STOP-V1", "F-VASI")]["prior_var_sum"] * 1e4
    prior_t = rank_map[("1 STOP-V1", "T-VASI")]["prior_var_sum"] * 1e4
    stopv_f_prereg = rank_map[("1 STOP-V1", "F-VASI")]["evr_sum"] * 1e4
    stopv_f_mc = [v * 1e4 for v in mc_map[("1 STOP-V1", "F-VASI")]["evr_sum"]]
    stopv_f_ess = rank_map[("1 STOP-V1", "F-VASI")]["min_ess"]

    w, h = 1180, 492
    lines = _svg_open(w, h, "Figure 3: Value-of-Information Ranking with Monte Carlo Ranges")
    lines.append(
        '<text x="24" y="34" font-size="18" font-weight="700">'
        "Figure 3. Pre-Registered Value-of-Information Ranking of Pending Trials (with 6-Seed MC Noise)"
        "</text>"
    )
    lines.append(
        '<text x="24" y="54" font-size="11.8" class="muted">'
        "Expected variance reduction (\u00d710\u207b\u2074) of combined oral + topical Phase 3 rate questions."
        "</text>"
    )
    lines.append(
        '<text x="24" y="70" font-size="11.8" class="muted">'
        "Filled diamonds = pre-registered single-seed draw; shaded bars &amp; hollow circles = 5 additional Monte Carlo seeds (min\u2013max and mean)."
        "</text>"
    )

    panels = [
        (
            f"A. F-VASI75 (Prior variance = {prior_f:.1f} \u00d710\u207b\u2074)",
            "F-VASI",
            320,
            710,
            28.0,
            C_V02,
        ),
        (
            f"B. T-VASI50 Upper Bound (Prior variance = {prior_t:.1f} \u00d710\u207b\u2074)",
            "T-VASI",
            765,
            1155,
            40.0,
            C_V05,
        ),
    ]
    top_y = 114
    row_h = 46

    for title, inst, x0, x1, xmax, col in panels:
        pw = x1 - x0
        lines.append(
            f'<text x="{x0}" y="{top_y - 14}" font-size="13.5" font-weight="700">{_esc(title)}</text>'
        )
        step = 10.0 if xmax >= 35 else 7.0
        tick = 0.0
        while tick <= xmax + 1e-9:
            gx = x0 + (tick / xmax) * pw
            lines.append(
                f'<line x1="{gx:.1f}" y1="{top_y}" x2="{gx:.1f}" y2="{top_y + len(groups) * row_h}" class="grid"/>'
            )
            lines.append(
                f'<text x="{gx:.1f}" y="{top_y + len(groups) * row_h + 18}" text-anchor="middle" font-size="11" class="muted">'
                f"{int(tick)}</text>"
            )
            tick += step
        lines.append(
            f'<line x1="{x0}" y1="{top_y + len(groups) * row_h}" x2="{x1}" y2="{top_y + len(groups) * row_h}" class="axis"/>'
        )

        for idx, (label, key) in enumerate(groups):
            cy = top_y + idx * row_h + row_h / 2
            if x0 < 400:
                lines.append(
                    f'<text x="{x0 - 12}" y="{cy + 4:.1f}" text-anchor="end" font-size="11.5" font-weight="500">'
                    f"{_esc(label)}</text>"
                )
            prereg_val = rank_map[(key, inst)]["evr_sum"] * 1e4
            mc_vals = [v * 1e4 for v in mc_map[(key, inst)]["evr_sum"]]
            mc_mean = mc_map[(key, inst)]["mean"] * 1e4
            lo, hi = min(mc_vals), max(mc_vals)

            # MC range bar + mean circle
            lines.append(
                f'<line x1="{_scale_x(lo, x0, xmax, pw):.1f}" y1="{cy:.1f}" '
                f'x2="{_scale_x(hi, x0, xmax, pw):.1f}" y2="{cy:.1f}" '
                f'stroke="{col}" stroke-width="5" stroke-linecap="round" opacity="0.35"/>'
            )
            lines.append(
                f'<circle cx="{_scale_x(mc_mean, x0, xmax, pw):.1f}" cy="{cy:.1f}" r="4.5" '
                f'fill="#ffffff" stroke="{col}" stroke-width="2"/>'
            )
            # Pre-registered draw diamond
            px_p = _scale_x(prereg_val, x0, xmax, pw)
            lines.append(
                f'<polygon points="{px_p:.1f},{cy - 6:.1f} {px_p + 6:.1f},{cy:.1f} '
                f'{px_p:.1f},{cy + 6:.1f} {px_p - 6:.1f},{cy:.1f}" fill="{col}"/>'
            )
            label_x = _scale_x(max(hi, prereg_val), x0, xmax, pw) + 10
            lines.append(
                f'<text x="{label_x:.1f}" y="{cy + 4:.1f}" font-size="10.5" class="muted">'
                f"{prereg_val:.1f} [{lo:.1f}\u2013{hi:.1f}]</text>"
            )

        lines.append(
            f'<text x="{(x0 + x1) / 2:.1f}" y="{top_y + len(groups) * row_h + 38}" text-anchor="middle" '
            f'font-size="11" class="muted">Expected Variance Reduction (\u00d710\u207b\u2074)</text>'
        )

    # Legend footer
    lines.append(
        '<text x="24" y="458" font-size="11" class="muted">'
        "Source: forecasts/voi/ranking/ranking-2026-10-22.json (pre-registered seed) &amp; monte-carlo-2026-10-22.json (seeds 2\u20136)."
        "</text>"
    )
    lines.append(
        '<text x="24" y="474" font-size="11" class="muted">'
        f"Note: STOP-V pre-registered F-VASI75 draw ({stopv_f_prereg:.1f}) sat above its 5-seed MC range "
        f"({min(stopv_f_mc):.1f}\u2013{max(stopv_f_mc):.1f}) due to low minimum ESS ({stopv_f_ess:.1f})."
        "</text>"
    )
    lines.append("</svg>")
    out = OUT_DIR / "fig3_voi_ranking_mc.svg"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for fn in (make_fig1, make_fig2, make_fig3):
        p = fn()
        print(f"Wrote {p.relative_to(ROOT)} ({p.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
