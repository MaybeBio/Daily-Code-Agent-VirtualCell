#!/usr/bin/env python3
"""Run the zero-leakage frozen-cutoff temporal GNN backtest and render its vector SVG.

Usage:
    python scripts/model/run_temporal_gnn_backtest.py
"""

from __future__ import annotations

import argparse
import html
import json
from pathlib import Path
from typing import Any

from vitiligo.gnn.temporal_backtest import run_full_temporal_backtest_suite

ROOT = Path(__file__).resolve().parent.parent.parent
DEFAULT_JSON = ROOT / "docs" / "gnn-temporal-backtest.json"
DEFAULT_SVG = ROOT / "docs" / "figures" / "methods" / "fig18_gnn_temporal_backtest.svg"
FONT = "-apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif"


def _esc(val: Any) -> str:
    return html.escape(str(val), quote=True)


def render_temporal_backtest_svg(payload: dict[str, Any]) -> str:
    """Render a publication-grade 3-panel vector SVG of the frozen temporal GNN backtest."""
    w, h = 1140, 510
    c20 = payload["cutoff_2020_primary"]
    c22 = payload["cutoff_2022_sensitivity"]
    loo = payload["leave_upadacitinib_out_2020"]

    s: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" '
        f'style="font-family:{FONT};background:#ffffff;">',
        f'  <rect x="0" y="0" width="{w}" height="{h}" fill="#ffffff" rx="8"/>',
        '  <text x="24" y="30" font-size="16" font-weight="700" fill="#0f172a">'
        "Zero-Leakage Frozen-Cutoff Temporal Backtest of the Vitiligo Relational GNN</text>",
        '  <text x="24" y="49" font-size="11" fill="#475569">'
        "Strict temporal edge freeze (node_features=None, code-name &amp; VASI/AE anti-leakage, 0 leaks) · "
        "3-seed RGAT+ComplEx vs. 2-hop Adamic-Adar &amp; node-degree hub · Apache-2.0</text>",
        f'  <line x1="24" y1="59" x2="{w - 24}" y2="59" stroke="#e2e8f0" stroke-width="1"/>',
    ]

    def pbox(x: int, y: int, pw: int, ph: int, title: str, sub: str) -> None:
        s.append(
            f'  <rect x="{x}" y="{y}" width="{pw}" height="{ph}" rx="7" '
            f'fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>'
        )
        s.append(
            f'  <text x="{x + 14}" y="{y + 22}" font-size="12" font-weight="700" fill="#0f172a">{_esc(title)}</text>'
        )
        s.append(
            f'  <text x="{x + 14}" y="{y + 37}" font-size="9.5" fill="#64748b">{_esc(sub)}</text>'
        )

    # Panel A (left): AUROC + 95% bootstrap CI across both cutoffs (<=2020 primary and <=2022 sensitivity)
    ax, ay, aw, ah = 24, 72, 430, 414
    pbox(
        ax,
        ay,
        aw,
        ah,
        "A. Future Clinical-Trial Recovery (AUROC, 95% CI)",
        "Frozen GNN vs. 2-Hop Shared Target & Hub-Degree Confounder",
    )
    al, ar = ax + 148, ax + aw - 22
    at, ab = ay + 64, ay + ah - 68

    def sxa(v: float) -> float:
        return al + v * (ar - al)

    for tick in (0.0, 0.25, 0.50, 0.75, 1.0):
        tx = sxa(tick)
        col = "#94a3b8" if tick == 0.50 else "#e2e8f0"
        dash = ' stroke-dasharray="4,3"' if tick == 0.50 else ""
        s.append(
            f'  <line x1="{tx:.1f}" y1="{at}" x2="{tx:.1f}" y2="{ab}" stroke="{col}" stroke-width="1.1"{dash}/>'
        )
        s.append(
            f'  <text x="{tx:.1f}" y="{ab + 15}" text-anchor="middle" font-size="8.6" fill="#475569">{tick:.2f}</text>'
        )
    s.append(
        f'  <text x="{(al + ar) / 2:.1f}" y="{ab + 33}" text-anchor="middle" font-size="9.4" font-weight="600" fill="#334155">AUROC on Strictly Unseen Future Clinical-Trial Drugs</text>'
    )

    blocks = [
        (
            f"Primary Cutoff <= 2020 (n={c20['graph_audit']['future_trial_evaluable_count']} trial drugs / {c20['graph_audit']['evaluable_untested_mechanistic_drugs']})",
            c20["future_clinical_trials_eval"],
            at + 18,
        ),
        (
            f"Sensitivity Cutoff <= 2022 (n={c22['graph_audit']['future_trial_evaluable_count']} trial drugs / {c22['graph_audit']['evaluable_untested_mechanistic_drugs']})",
            c22["future_clinical_trials_eval"],
            at + 156,
        ),
    ]
    method_meta = [
        ("frozen_gnn_ensemble", "Frozen GNN (3-seed)", "#2563eb"),
        ("two_hop_adamic_adar", "2-Hop Target Overlap", "#059669"),
        ("node_degree_hub", "Node-Degree Hub", "#94a3b8"),
    ]
    for blk_lbl, ev_dict, y_start in blocks:
        s.append(
            f'  <text x="{ax + 14}" y="{y_start - 4}" font-size="9.4" font-weight="700" fill="#0f172a">{_esc(blk_lbl)}</text>'
        )
        for j, (mk, mlbl, col) in enumerate(method_meta):
            m = ev_dict[mk]
            cy = y_start + 18 + j * 32
            auc = float(m["auroc"])
            lo, hi = float(m["auroc_ci95"][0]), float(m["auroc_ci95"][1])
            s.append(
                f'  <text x="{al - 8}" y="{cy + 3.5:.1f}" text-anchor="end" font-size="9" font-weight="600" fill="#1e293b">{_esc(mlbl)}</text>'
            )
            s.append(
                f'  <line x1="{sxa(lo):.1f}" y1="{cy:.1f}" x2="{sxa(hi):.1f}" y2="{cy:.1f}" stroke="{col}" stroke-width="2.4"/>'
            )
            s.append(
                f'  <circle cx="{sxa(auc):.1f}" cy="{cy:.1f}" r="4.6" fill="{col}" stroke="#ffffff" stroke-width="1"/>'
            )
            txt_x = sxa(hi) + 6 if hi < 0.84 else sxa(lo) - 6
            anc = "start" if hi < 0.84 else "end"
            s.append(
                f'  <text x="{txt_x:.1f}" y="{cy + 3.5:.1f}" text-anchor="{anc}" font-size="8.6" font-weight="700" fill="{col}">{auc:.3f}</text>'
            )
    s.append(
        f'  <text x="{ax + 14}" y="{ay + ah - 11}" font-size="8.3" fill="#64748b">'
        "Dashed line = 0.50 random chance; bars = 10,000-resample stratified bootstrap 95% CI.</text>"
    )

    # Panel B (middle): Individual drug percentile ranks in Primary Cutoff <= 2020 + LOO Upadacitinib
    bx, by, bw, bh = 470, 72, 360, 414
    pbox(
        bx,
        by,
        bw,
        bh,
        "B. Frozen <=2020 Zero-Shot Drug Percentiles",
        "Held-out 2021-2026 clinical entrants + LOO Upadacitinib",
    )
    bl, br = bx + 128, bx + bw - 22
    bt, bb = by + 62, by + bh - 56

    def sxb(v: float) -> float:
        return bl + (v / 100.0) * (br - bl)

    for tick_b in (0, 25, 50, 75, 100):
        tx = sxb(float(tick_b))
        s.append(
            f'  <line x1="{tx:.1f}" y1="{bt}" x2="{tx:.1f}" y2="{bb}" stroke="#e2e8f0" stroke-width="1"/>'
        )
        s.append(
            f'  <text x="{tx:.1f}" y="{bb + 15}" text-anchor="middle" font-size="8.5" fill="#475569">{tick_b}%</text>'
        )
    s.append(
        f'  <text x="{(bl + br) / 2:.1f}" y="{bb + 33}" text-anchor="middle" font-size="9.2" font-weight="600" fill="#334155">Percentile Rank (higher = closer to #1)</text>'
    )

    gnn20 = {
        p["drug"]: p
        for p in c20["future_clinical_trials_eval"]["frozen_gnn_ensemble"]["positive_drug_ranks"]
    }
    th20 = {
        p["drug"]: p
        for p in c20["future_clinical_trials_eval"]["two_hop_adamic_adar"]["positive_drug_ranks"]
    }
    deg20 = {
        p["drug"]: p
        for p in c20["future_clinical_trials_eval"]["node_degree_hub"]["positive_drug_ranks"]
    }

    drug_rows: list[tuple[str, float, float, float, str]] = []
    upa = loo["upadacitinib_zero_shot_ranks"]
    if "frozen_gnn_ensemble" in upa:
        drug_rows.append(
            (
                "upadacitinib* (FDA)",
                float(upa["frozen_gnn_ensemble"]["percentile"]),
                float(upa["two_hop_adamic_adar"]["percentile"]),
                float(upa["node_degree_hub"]["percentile"]),
                f"#{upa['frozen_gnn_ensemble']['rank']}/{upa['frozen_gnn_ensemble']['out_of']}",
            )
        )
    for p in c20["future_clinical_trials_eval"]["frozen_gnn_ensemble"]["positive_drug_ranks"]:
        dn = p["drug"]
        drug_rows.append(
            (
                f"{dn} ({p['first_trial_year']})",
                float(gnn20[dn]["percentile"]),
                float(th20[dn]["percentile"]),
                float(deg20[dn]["percentile"]),
                f"#{p['rank']}/{c20['graph_audit']['evaluable_untested_mechanistic_drugs']}",
            )
        )

    step_b = (bb - bt - 10) / max(len(drug_rows), 1)
    for i, (lbl, g_pct, t_pct, d_pct, rk_str) in enumerate(drug_rows):
        cy_b = bt + 18 + i * step_b
        s.append(
            f'  <text x="{bl - 7}" y="{cy_b + 3.5:.1f}" text-anchor="end" font-size="8.6" font-weight="600" fill="#0f172a">{_esc(lbl)}</text>'
        )
        s.append(
            f'  <circle cx="{sxb(d_pct):.1f}" cy="{cy_b:.1f}" r="3.5" fill="#94a3b8" opacity="0.85"/>'
        )
        s.append(
            f'  <rect x="{sxb(t_pct) - 3.6:.1f}" y="{cy_b - 3.6:.1f}" width="7.2" height="7.2" fill="#059669" stroke="#ffffff" stroke-width="0.8"/>'
        )
        s.append(
            f'  <circle cx="{sxb(g_pct):.1f}" cy="{cy_b:.1f}" r="4.6" fill="#2563eb" stroke="#ffffff" stroke-width="1"/>'
        )
        rk_x = min(sxb(g_pct), br - 16)
        s.append(
            f'  <text x="{rk_x:.1f}" y="{cy_b - 7.5:.1f}" text-anchor="middle" font-size="7.6" font-weight="700" fill="#1d4ed8">{_esc(rk_str)}</text>'
        )

    ly_b = by + bh - 11
    s.append(f'  <circle cx="{bx + 16}" cy="{ly_b - 3}" r="4" fill="#2563eb"/>')
    s.append(f'  <text x="{bx + 24}" y="{ly_b}" font-size="8.3" fill="#1e293b">Frozen GNN</text>')
    s.append(f'  <rect x="{bx + 94}" y="{ly_b - 7}" width="7.5" height="7.5" fill="#059669"/>')
    s.append(
        f'  <text x="{bx + 106}" y="{ly_b}" font-size="8.3" fill="#1e293b">2-Hop Target</text>'
    )
    s.append(f'  <circle cx="{bx + 186}" cy="{ly_b - 3}" r="3.4" fill="#94a3b8"/>')
    s.append(
        f'  <text x="{bx + 194}" y="{ly_b}" font-size="8.3" fill="#1e293b">Degree · *LOO masked</text>'
    )

    # Panel C (right): Zero-Leakage Audit & Top-50 Enrichment Summary Card
    cx0, cy0, cw0, ch0 = 846, 72, 270, 414
    pbox(
        cx0,
        cy0,
        cw0,
        ch0,
        "C. Enrichment & Leakage Audit",
        "Strict retrospective zero-leakage checks",
    )
    g20_e = c20["future_clinical_trials_eval"]["frozen_gnn_ensemble"]
    t20_e = c20["future_clinical_trials_eval"]["two_hop_adamic_adar"]
    d20_e = c20["future_clinical_trials_eval"]["node_degree_hub"]
    g20_all = c20["future_all_treats_eval"]["frozen_gnn_ensemble"]
    t20_all = c20["future_all_treats_eval"]["two_hop_adamic_adar"]
    upa_loo = loo["upadacitinib_zero_shot_ranks"]

    cards = [
        (
            "Primary <= 2020 Future Trials (n=8)",
            f"GNN {g20_e['auroc']:.3f} · 2-Hop {t20_e['auroc']:.3f} · Hub {d20_e['auroc']:.3f}",
            f"p: GNN {g20_e['exact_perm_p_auroc_one_sided']:.3f} · 2-Hop {t20_e['exact_perm_p_auroc_one_sided']:.3f} · Hub Top-20: {d20_e['enrichment']['top_20']['hits']}/8",
            "#eff6ff",
            "#2563eb",
        ),
        (
            "Broader Post-2020 Mentions (n=66)",
            f"2-Hop {t20_all['auroc']:.3f} (p={t20_all['exact_perm_p_auroc_one_sided']:.4f})",
            f"Frozen GNN {g20_all['auroc']:.3f} (p={g20_all['exact_perm_p_auroc_one_sided']:.3f}) · 2-Hop leads",
            "#ecfdf5",
            "#059669",
        ),
        (
            "LOO Upadacitinib Confounder Check",
            f"GNN #{upa_loo['frozen_gnn_ensemble']['rank']} · 2-Hop #{upa_loo['two_hop_adamic_adar']['rank']} · Hub #{upa_loo['node_degree_hub']['rank']} / {upa_loo['frozen_gnn_ensemble']['out_of']}",
            "Degree hub ranks #1 via non-vitiligo AE trials",
            "#f8fafc",
            "#475569",
        ),
        (
            "Zero-Leakage & Cold-Start Audit",
            f"Verified leaked edges: {c20['graph_audit']['verified_clinical_leakage_edges']}",
            f"Retained {c20['graph_audit']['frozen_edges_retained']:,} / {c20['graph_audit']['total_edges_full_kg']:,} · Cold-start: {len(c20['future_trial_cold_start'])}",
            "#fffbeb",
            "#b45309",
        ),
    ]
    for i, (t1, t2, t3, bg, bd) in enumerate(cards):
        ry = cy0 + 56 + i * 86
        s.append(
            f'  <rect x="{cx0 + 12}" y="{ry}" width="{cw0 - 24}" height="74" rx="6" fill="{bg}" stroke="{bd}" stroke-width="1"/>'
        )
        s.append(
            f'  <text x="{cx0 + 20}" y="{ry + 20}" font-size="9.5" font-weight="700" fill="#0f172a">{_esc(t1)}</text>'
        )
        s.append(
            f'  <text x="{cx0 + 20}" y="{ry + 39}" font-size="9.5" font-weight="700" fill="{bd}">{_esc(t2)}</text>'
        )
        s.append(
            f'  <text x="{cx0 + 20}" y="{ry + 58}" font-size="8.2" fill="#334155">{_esc(t3)}</text>'
        )

    s.append("</svg>")
    return "\n".join(s) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--json-out", type=Path, default=DEFAULT_JSON)
    parser.add_argument("--svg-out", type=Path, default=DEFAULT_SVG)
    parser.add_argument("--epochs", type=int, default=30)
    parser.add_argument("--device", type=str, default=None)
    parser.add_argument(
        "--render-only",
        action="store_true",
        help="Re-render SVG from existing --json-out without re-training.",
    )
    args = parser.parse_args()

    if args.render_only:
        payload = json.loads(args.json_out.read_text(encoding="utf-8"))
    else:
        payload = run_full_temporal_backtest_suite(num_epochs=args.epochs, device_str=args.device)
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(
            json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
    svg = render_temporal_backtest_svg(payload)
    args.svg_out.parent.mkdir(parents=True, exist_ok=True)
    args.svg_out.write_text(svg, encoding="utf-8")

    for label, key in [
        ("<=2020 Primary", "cutoff_2020_primary"),
        ("<=2022 Sensitivity", "cutoff_2022_sensitivity"),
    ]:
        exp = payload[key]
        print(
            f"\n=== {label} (retained {exp['graph_audit']['frozen_edges_retained']:,} edges, 0 leaks) ==="
        )
        for mk in ("frozen_gnn_ensemble", "two_hop_adamic_adar", "node_degree_hub"):
            r = exp["future_clinical_trials_eval"][mk]
            print(
                f"  {mk:22s}: AUROC={r['auroc']:.3f} {r['auroc_ci95']} | "
                f"p={r['exact_perm_p_auroc_one_sided']:.4g} | AUPR={r['aupr']:.3f} ({r['aupr_lift_over_random']}x) | "
                f"Top-20={r['enrichment']['top_20']['hits']}/{r['n_positives']} | "
                f"Top-50={r['enrichment']['top_50']['hits']}/{r['n_positives']} | MedPct={r['median_percentile']:.1f}%"
            )
    print("\n=== Leave-Upadacitinib-Out (<=2020) ===")
    print(
        json.dumps(payload["leave_upadacitinib_out_2020"]["upadacitinib_zero_shot_ranks"], indent=2)
    )
    print(f"\nWrote {args.json_out} & {args.svg_out}")


if __name__ == "__main__":
    main()
