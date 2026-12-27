#!/usr/bin/env python3
"""Render Figure 21 — Seal #34 Topical Co-Formulation Flux, Cutaneous ADME & openFDA FAERS Safety."""

from __future__ import annotations

import json
import math
from html import escape
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
IN_JSON = ROOT / "docs" / "durability" / "data" / "topical-coformulation-exposure-safety.json"
OUT_SVG = ROOT / "docs" / "figures" / "methods" / "fig21_topical_coformulation_safety.svg"


def build_svg(data: dict) -> str:
    w, h = 1480, 980
    s = data["summary"]
    arm1 = data["arm1_epidermal_flux_and_margin"]
    arm2 = data["arm2_cutaneous_adme_expression"]
    arm3 = data["arm3_openfda_labels_and_faers"]
    arm4 = data["arm4_coformulation_matrix"]

    parts: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" font-family="-apple-system, BlinkMacSystemFont, \'Segoe UI\', Helvetica, Arial, sans-serif">',
        f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
        # Header
        '<text x="36" y="40" font-size="21" font-weight="700" fill="#111827">Seal #34: Topical Co-Formulation Flux, Cutaneous ADME &amp; Live openFDA FAERS Safety</text>',
        f'<text x="36" y="62" font-size="12.5" fill="#4b5563">Protocol {escape(data["protocol_id"])} · SHA-256 {escape(data["seal"]["sha256_prefix"])} · {s["gates_passed"]}/{s["gates_total"]} Primary Gates PASS · Strictly &lt; perturbation_in_vitro · Apache-2.0</text>',
    ]

    # ---------- Panel A: Top-Left (J_max vs Ep Margin) ----------
    ax, ay, aw, ah = 36, 84, 692, 415
    parts.append(
        f'<rect x="{ax}" y="{ay}" width="{aw}" height="{ah}" rx="8" fill="#f9fafb" stroke="#e5e7eb"/>'
    )
    f1 = arm1["gate_f1"]
    parts.append(
        f'<text x="{ax + 16}" y="{ay + 26}" font-size="14" font-weight="700" fill="#111827">A. Saturated Stratum-Corneum Flux (log10 J_max) &amp; Margin</text>'
    )
    parts.append(
        f'<text x="{ax + 16}" y="{ay + 44}" font-size="11.5" fill="#4b5563">F1 [{f1["verdict"]}]: Topicals vs non-passive AUROC {f1["auroc"]:.3f} (p={f1["mann_whitney_p_greater"]:.4f}) · F2 [{arm1["gate_f2"]["verdict"]}]: RUX + {arm1["gate_f2"]["n_leads_clearing_10x"]}/5 leads &gt;=10x</text>'
    )

    show_drugs = [
        "MINOXIDIL",
        "CRISABOROLE",
        "RUXOLITINIB",
        "DELGOCITINIB",
        "TAPINAROF",
        "TRETINOIN",
        "ROFLUMILAST",
        "MAVORIXAFOR",
        "VILAZODONE",
        "NETARSUDIL",
        "MARAVIROC",
        "PAZOPANIB",
        "TACROLIMUS",
        "AFAMELANOTIDE",
    ]
    by_drug = {r["drug"]: r for r in arm1["per_compound"]}
    rows_a = [by_drug[d] for d in show_drugs if d in by_drug]
    rows_a.sort(key=lambda r: float(r["log10_j_max_ug_cm2_h"]), reverse=True)

    bar_x0 = ax + 148
    bar_w = 345
    min_j, max_j = -10.0, 2.0

    def map_j(val: float) -> float:
        clamped = max(min_j, min(max_j, val))
        return bar_x0 + ((clamped - min_j) / (max_j - min_j)) * bar_w

    # Gridlines
    for tick in (-8, -6, -4, -2, 0, 2):
        tx = map_j(float(tick))
        parts.append(
            f'<line x1="{tx:.1f}" y1="{ay + 58}" x2="{tx:.1f}" y2="{ay + 372}" stroke="#e5e7eb" stroke-dasharray="3,3"/>'
        )
        parts.append(
            f'<text x="{tx:.1f}" y="{ay + 388}" font-size="10" fill="#6b7280" text-anchor="middle">{tick}</text>'
        )
    parts.append(
        f'<text x="{bar_x0 + bar_w / 2:.1f}" y="{ay + 404}" font-size="10.5" fill="#374151" text-anchor="middle">log10 J_max (µg / cm² / h)</text>'
    )

    role_colors = {
        "TOPICAL_BACKBONE": "#1d4ed8",
        "TOPICAL_CONTROL_AND_LEAD": "#059669",
        "ADDON_LEAD": "#0f766e",
        "TOPICAL_CONTROL": "#60a5fa",
        "NON_PASSIVE_CONTROL": "#dc2626",
        "NON_PASSIVE_AND_KIT_CTRL": "#b91c1c",
    }

    row_h = 21.5
    for idx, r in enumerate(rows_a):
        ry = ay + 64 + idx * row_h
        col = role_colors.get(r["role"], "#6b7280")
        jval = float(r["log10_j_max_ug_cm2_h"])
        x_end = map_j(jval)
        x_zero = map_j(-10.0)
        bw = max(3.0, x_end - x_zero)
        parts.append(
            f'<text x="{bar_x0 - 8}" y="{ry + 12}" font-size="10.5" font-weight="600" fill="#1f2937" text-anchor="end">{escape(r["drug"])}</text>'
        )
        parts.append(
            f'<rect x="{x_zero:.1f}" y="{ry + 2}" width="{bw:.1f}" height="13" rx="2" fill="{col}"/>'
        )
        mar = r.get("epidermal_margin_central")
        mar_txt = (
            f"{jval:+.2f} | {mar:,.0f}x"
            if (mar is not None and mar >= 10)
            else (f"{jval:+.2f} | {mar:.1f}x" if mar is not None else f"{jval:+.2f}")
        )
        parts.append(
            f'<text x="{bar_x0 + bar_w + 10}" y="{ry + 12}" font-size="10" fill="#374151">{escape(mar_txt)}</text>'
        )

    # ---------- Panel B: Top-Right (Cutaneous ADME in Human Vitiligo Skin) ----------
    bx, by, bw_box, bh = 748, 84, 696, 415
    parts.append(
        f'<rect x="{bx}" y="{by}" width="{bw_box}" height="{bh}" rx="8" fill="#f9fafb" stroke="#e5e7eb"/>'
    )
    f3 = arm2["gate_f3"]
    parts.append(
        f'<text x="{bx + 16}" y="{by + 26}" font-size="14" font-weight="700" fill="#111827">B. Human Vitiligo Skin ADME Expression (GSE311770 + GSE298871)</text>'
    )
    parts.append(
        f'<text x="{bx + 16}" y="{by + 44}" font-size="11.5" fill="#4b5563">F3 [{f3["verdict"]}]: PL/LS CES1 {f3["pl_ls_median_ces1_cpm"]:.1f}, CES2 {f3["pl_ls_median_ces2_cpm"]:.1f} vs CYP3A4 {f3["pl_ls_median_cyp3a4_cpm"]:.3f} CPM (p={f3["wilcoxon_p_ces_gt_cyp3a4"]:.1e})</text>'
    )

    adme_rows = sorted(
        arm2["per_gene"].values(),
        key=lambda g: float(g["gse311770_pl_ls_median_cpm"]),
        reverse=True,
    )
    bx0 = bx + 105
    b_barw = 340
    max_cpm = max([float(g["gse311770_pl_ls_median_cpm"]) for g in adme_rows] + [10.0])
    max_log_cpm = math.log10(max_cpm + 1.0)

    parts.append(
        f'<text x="{bx0 + b_barw + 12}" y="{by + 62}" font-size="10.5" font-weight="700" fill="#374151">PL/LS CPM · Kerat / Mel / Myel (%+)</text>'
    )
    for idx, g in enumerate(adme_rows):
        ry = by + 72 + idx * 25.5
        sym = g["symbol"]
        cpm = float(g["gse311770_pl_ls_median_cpm"])
        frac = math.log10(cpm + 1.0) / max(max_log_cpm, 1e-6)
        w_bar = max(2.0, frac * b_barw)
        col = (
            "#059669"
            if sym.startswith("CES")
            else (
                "#dc2626"
                if sym == "CYP3A4"
                else ("#2563eb" if sym.startswith("ABC") else "#6366f1")
            )
        )
        parts.append(
            f'<text x="{bx0 - 8}" y="{ry + 13}" font-size="11" font-weight="700" fill="#1f2937" text-anchor="end">{escape(sym)}</text>'
        )
        parts.append(
            f'<rect x="{bx0}" y="{ry + 2}" width="{w_bar:.1f}" height="15" rx="2.5" fill="{col}"/>'
        )
        sc = g["gse298871_by_lineage"]
        sc_txt = f"{cpm:5.1f} | K {sc['Keratinocyte']['pct_positive']:.0f}% · M {sc['Melanocyte']['pct_positive']:.0f}% · My {sc['Myeloid']['pct_positive']:.0f}%"
        parts.append(
            f'<text x="{bx0 + b_barw + 12}" y="{ry + 13}" font-size="10" fill="#374151">{escape(sc_txt)}</text>'
        )

    parts.append(
        f'<text x="{bx + 16}" y="{by + 401}" font-size="9.5" fill="#4b5563">Green: esterases (NETARSUDIL bioactivation) · Red: hepatic CYP3A4 (trace) · Indigo: CYP/UGT · Blue: ABC efflux</text>'
    )

    # ---------- Panel C: Bottom-Left (Live openFDA FAERS Depigmentation ROR) ----------
    cx, cy, cw, ch = 36, 518, 692, 430
    parts.append(
        f'<rect x="{cx}" y="{cy}" width="{cw}" height="{ch}" rx="8" fill="#f9fafb" stroke="#e5e7eb"/>'
    )
    f4 = arm3["gate_f4"]
    bg = arm3["faers_background"]
    parts.append(
        f'<text x="{cx + 16}" y="{cy + 26}" font-size="14" font-weight="700" fill="#111827">C. Live openFDA FAERS Depigmentation / Vitiligo Signal (ROR)</text>'
    )
    parts.append(
        f'<text x="{cx + 16}" y="{cy + 44}" font-size="11.5" fill="#4b5563">F4 [{f4["verdict"]}]: {len(f4["kit_controls_passing"])}/{f4["kit_controls_total"]} KIT controls flagged vs {len(f4["addon_leads_flagged"])}/{f4["addon_leads_total"]} add-on leads (N={bg["grand_total_reports"]:,} FAERS)</text>'
    )

    faers_order = [
        "PAZOPANIB",
        "IMATINIB",
        "SUNITINIB",
        "PEXIDARTINIB",
        "RUXOLITINIB",
        "ROFLUMILAST",
        "MAVORIXAFOR",
        "NETARSUDIL",
        "MARAVIROC",
        "VILAZODONE",
        "CRISABOROLE",
        "TAPINAROF",
    ]
    faers_map = arm3["faers_disproportionality"]
    cx0 = cx + 130
    c_w = 340
    min_lr, max_lr = -2.0, 6.0

    def map_lr(val: float) -> float:
        cl = max(min_lr, min(max_lr, val))
        return cx0 + ((cl - min_lr) / (max_lr - min_lr)) * c_w

    # Reference vertical lines at ROR = 1 (log2=0) and ROR = 3 (log2=1.585)
    rx1 = map_lr(math.log2(1.0))
    rx3 = map_lr(math.log2(3.0))
    parts.append(
        f'<line x1="{rx1:.1f}" y1="{cy + 60}" x2="{rx1:.1f}" y2="{cy + 384}" stroke="#9ca3af" stroke-dasharray="4,3" stroke-width="1.2"/>'
    )
    parts.append(
        f'<line x1="{rx3:.1f}" y1="{cy + 60}" x2="{rx3:.1f}" y2="{cy + 384}" stroke="#dc2626" stroke-dasharray="4,3" stroke-width="1.2"/>'
    )
    parts.append(
        f'<text x="{rx3 + 4:.1f}" y="{cy + 57}" font-size="9.5" font-weight="600" fill="#dc2626">ROR = 3 gate</text>'
    )
    for tick in (0.5, 1, 4, 16, 64):
        tx = map_lr(math.log2(tick))
        parts.append(
            f'<text x="{tx:.1f}" y="{cy + 399}" font-size="10" fill="#6b7280" text-anchor="middle">{tick}x</text>'
        )
    parts.append(
        f'<text x="{cx0 + c_w / 2:.1f}" y="{cy + 416}" font-size="10.5" fill="#374151" text-anchor="middle">Reporting Odds Ratio (log2 scale, 95% Wald CI) · *RUXOLITINIB = indication-confounded</text>'
    )

    kit_set = {"PAZOPANIB", "IMATINIB", "SUNITINIB", "PEXIDARTINIB"}
    lead_set = {"ROFLUMILAST", "MAVORIXAFOR", "NETARSUDIL", "MARAVIROC", "VILAZODONE"}

    for idx, drug in enumerate(faers_order):
        fr = faers_map.get(drug)
        if not fr:
            continue
        ry = cy + 68 + idx * 26
        ds = fr["depigmentation_stats"]
        col = "#dc2626" if drug in kit_set else ("#059669" if drug in lead_set else "#2563eb")
        parts.append(
            f'<text x="{cx0 - 8}" y="{ry + 4}" font-size="10.5" font-weight="600" fill="#1f2937" text-anchor="end">{escape(drug + ("*" if drug == "RUXOLITINIB" else ""))}</text>'
        )
        if (
            ds["ror"] is not None
            and fr["total_faers_reports"] > 0
            and fr["depigmentation_reports"] > 0
        ):
            ror_v = max(float(ds["ror"]), 0.25)
            lo_v = max(float(ds["ci95_low"] or ror_v), 0.25)
            hi_v = max(float(ds["ci95_high"] or ror_v), 0.25)
            px = map_lr(math.log2(ror_v))
            x1 = map_lr(math.log2(lo_v))
            x2 = map_lr(math.log2(hi_v))
            parts.append(
                f'<line x1="{x1:.1f}" y1="{ry}" x2="{x2:.1f}" y2="{ry}" stroke="{col}" stroke-width="2"/>'
            )
            parts.append(f'<circle cx="{px:.1f}" cy="{ry}" r="4.5" fill="{col}"/>')
            lbl_txt = f"{fr['depigmentation_reports']}/{fr['total_faers_reports']:,} · ROR {ds['ror']:.2f}"
        elif fr["total_faers_reports"] > 0:
            px = map_lr(min_lr)
            parts.append(
                f'<circle cx="{px:.1f}" cy="{ry}" r="4" fill="#ffffff" stroke="{col}" stroke-width="2"/>'
            )
            sparse = " (sparse N)" if fr["total_faers_reports"] < 30 else ""
            lbl_txt = f"0/{fr['total_faers_reports']:,} · 0 events{sparse}"
        else:
            lbl_txt = f"{fr['depigmentation_reports']}/{fr['total_faers_reports']:,} · no reports"
        parts.append(
            f'<text x="{cx0 + c_w + 10}" y="{ry + 4}" font-size="10" fill="#374151">{escape(lbl_txt)}</text>'
        )

    # ---------- Panel D: Bottom-Right (Unified RUXOLITINIB Co-Formulation Decision Matrix) ----------
    dx, dy, dw, dh = 748, 518, 696, 430
    parts.append(
        f'<rect x="{dx}" y="{dy}" width="{dw}" height="{dh}" rx="8" fill="#f9fafb" stroke="#e5e7eb"/>'
    )
    f5 = arm4["gate_f5"]
    parts.append(
        f'<text x="{dx + 16}" y="{dy + 26}" font-size="14" font-weight="700" fill="#111827">D. RUXOLITINIB 1.5% Backbone Co-Formulation Blueprint (F5: {f5["verdict"]})</text>'
    )
    parts.append(
        f'<text x="{dx + 16}" y="{dy + 44}" font-size="11.5" fill="#4b5563">Deterministic vehicle compatibility, pH/esterase traps, and Stage 2\u20133 formulation rules</text>'
    )

    tier_style = {
        "SINGLE_VEHICLE_COMPATIBLE_LEAD": ("#dcfce7", "#166534", "SINGLE VEHICLE"),
        "SEQUENTIAL_OR_PH_TUNED_VEHICLE_NEEDED": ("#fef3c7", "#92400e", "SEQUENTIAL / pH TUNED"),
        "LOW_EXPOSURE_OR_SAFETY_BLOCKED": ("#fee2e2", "#991b1b", "LOW MARGIN / BLOCKED"),
    }

    for idx, card in enumerate(arm4["pair_cards"]):
        ry = dy + 60 + idx * 71
        bg_c, fg_c, short_t = tier_style.get(
            card["coformulation_tier"], ("#e5e7eb", "#374151", "OTHER")
        )
        parts.append(
            f'<rect x="{dx + 14}" y="{ry}" width="{dw - 28}" height="62" rx="6" fill="#ffffff" stroke="#e5e7eb"/>'
        )
        parts.append(
            f'<text x="{dx + 24}" y="{ry + 19}" font-size="12" font-weight="700" fill="#111827">{escape(card["pair"])}</text>'
        )
        parts.append(
            f'<rect x="{dx + dw - 186}" y="{ry + 7}" width="158" height="19" rx="9" fill="{bg_c}"/>'
        )
        parts.append(
            f'<text x="{dx + dw - 107}" y="{ry + 20}" font-size="9.5" font-weight="700" fill="{fg_c}" text-anchor="middle">{escape(short_t)}</text>'
        )
        m = card["epidermal_margin_central"]
        m_txt = f"Margin {m:,.1f}x" if m is not None else "Margin n/a"
        flags_txt = (
            ", ".join(card["chemistry_flags"])
            if card["chemistry_flags"]
            else "No chemical/pH flags"
        )
        line1 = f"MW {card['mw_da']:.1f} Da · cLogP {card['clogp']:.2f} · {m_txt} · FAERS depig {card['faers_depigmentation_reports']}"
        parts.append(
            f'<text x="{dx + 24}" y="{ry + 36}" font-size="10.2" fill="#374151">{escape(line1)}</text>'
        )
        if len(flags_txt) > 96:
            flags_txt = flags_txt[:93] + "..."
        parts.append(
            f'<text x="{dx + 24}" y="{ry + 52}" font-size="10" fill="#6b7280">{escape(flags_txt)}</text>'
        )

    parts.append("</svg>")
    return "\n".join(parts) + "\n"


def main() -> None:
    data = json.loads(IN_JSON.read_text(encoding="utf-8"))
    svg = build_svg(data)
    OUT_SVG.parent.mkdir(parents=True, exist_ok=True)
    OUT_SVG.write_text(svg, encoding="utf-8")
    print(f"Wrote {OUT_SVG} ({len(svg):,} bytes)")


if __name__ == "__main__":
    main()
