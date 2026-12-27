#!/usr/bin/env python3
"""Render Figure 16: 4-panel vector SVG for Seal #32 topical permeation, ChEMBL potency & KIT selectivity."""

from __future__ import annotations

import json
from html import escape
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
DATA_JSON = ROOT / "docs" / "durability" / "data" / "topical-potency-selectivity-validation.json"
OUT_SVG = ROOT / "docs" / "figures" / "methods" / "fig16_topical_potency_kit_selectivity.svg"

W, H = 1440, 960


def _t(
    x: float,
    y: float,
    text: str,
    *,
    size: float = 11,
    weight: str = "400",
    fill: str = "#1e293b",
    anchor: str = "start",
    font: str = "system-ui, -apple-system, Helvetica, Arial, sans-serif",
) -> str:
    return (
        f'<text x="{x:.1f}" y="{y:.1f}" font-family="{font}" font-size="{size}" '
        f'font-weight="{weight}" fill="{fill}" style="fill:{fill};" text-anchor="{anchor}">'
        f"{escape(text)}</text>"
    )


def build_svg(data: dict[str, Any]) -> str:
    summ = data["summary"]
    refs = data["arm1_topical_permeation"]["dermatology_references"]
    leads = data["per_lead"]
    by_name = {r["drug_name"]: r for r in leads}
    skin_genes = data["arm4_human_skin_target_engagement"]["per_gene"]
    p3b = data["arm3_biochemical_kit_selectivity"]["gate_p3b"]

    parts: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',
        f'<rect width="{W}" height="{H}" fill="#f8fafc"/>',
        # Crisp white publication header matching Figures 1-15
        f'<rect x="0" y="0" width="{W}" height="74" fill="#ffffff"/>',
        f'<line x1="0" y1="74" x2="{W}" y2="74" stroke="#cbd5e1" stroke-width="1.5"/>',
        _t(
            28,
            32,
            "Seal #32 (Apache-2.0 / ChEMBL 37): Topical Permeation, Potency, Hidden KIT Collisions & Skin Target Safety",
            size=18.2,
            weight="700",
            fill="#0f172a",
        ),
        _t(
            28,
            55,
            (
                f"PREREG-TOPICAL-PERMEATION-POTENCY-KIT-SELECTIVITY-2026-V1 (SHA-256 {data['seal']['sha256_prefix']}...)  |  "
                f"29 Seal #31 Leads + 10 Derm Refs  |  "
                f"Gates: {summ['gates_passed']}/{summ['gates_total']} PASS (P1-P5)  |  "
                f"Hidden KIT Caught: LINIFANIB & EDICOTINIB"
            ),
            size=10.9,
            weight="500",
            fill="#475569",
        ),
    ]

    for px, py, pw, ph in (
        (20, 90, 690, 412),
        (730, 90, 690, 412),
        (20, 520, 690, 420),
        (730, 520, 690, 420),
    ):
        parts.append(
            f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="10" '
            'fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>'
        )

    # =========================================================================
    # PANEL A: Transdermal Permeation Space (MW vs Potts-Guy log10 Kp)
    # =========================================================================
    parts.append(
        _t(
            38,
            116,
            "A. Transdermal Permeation Calibration: MW vs. Potts-Guy log10 Kp (P1 PASS)",
            size=13.5,
            weight="700",
            fill="#0f172a",
        )
    )
    parts.append(
        _t(
            38,
            134,
            "8/8 classic derm creams <=500 Da (med -2.39 vs macrolides -3.97); MAVORIXAFOR matches RUXOLITINIB cream",
            size=9.7,
            fill="#475569",
        )
    )

    ax, ay, aw, ah = 82, 156, 600, 272
    mw_lo, mw_hi = 180.0, 840.0
    kp_lo, kp_hi = -4.75, 0.05

    def xa(mw: float) -> float:
        return ax + (min(max(mw, mw_lo), mw_hi) - mw_lo) / (mw_hi - mw_lo) * aw

    def ya(kp: float) -> float:
        return ay + ah - (min(max(kp, kp_lo), kp_hi) - kp_lo) / (kp_hi - kp_lo) * ah

    # Shaded windows
    parts.append(
        f'<rect x="{ax}" y="{ay}" width="{xa(500.0) - ax:.1f}" height="{ya(-3.5) - ay:.1f}" fill="#ecfdf5" opacity="0.82"/>'
    )
    parts.append(
        f'<rect x="{xa(500.0):.1f}" y="{ay}" width="{xa(650.0) - xa(500.0):.1f}" height="{ya(-4.5) - ay:.1f}" fill="#eff6ff" opacity="0.58"/>'
    )
    parts.append(
        _t(
            ax + 8,
            ay + 14,
            "Passive Topical Window (MW <= 500, log10 Kp >= -3.5)",
            size=8.8,
            weight="700",
            fill="#065f46",
        )
    )
    parts.append(
        _t(
            xa(575.0),
            ay + 14,
            "Enhanced Topical",
            size=8.6,
            weight="700",
            fill="#1d4ed8",
            anchor="middle",
        )
    )
    parts.append(
        _t(
            xa(748.0),
            ay + 14,
            ">650 Da / Macrolides",
            size=8.4,
            weight="600",
            fill="#64748b",
            anchor="middle",
        )
    )

    # Grid lines
    for mv in (200, 300, 400, 500, 600, 700, 800):
        px = xa(mv)
        is_cut = mv == 500
        col = "#059669" if is_cut else "#e2e8f0"
        sw = "1.3" if is_cut else "1"
        dash = ' stroke-dasharray="4,3"' if is_cut else ""
        parts.append(
            f'<line x1="{px:.1f}" y1="{ay}" x2="{px:.1f}" y2="{ay + ah}" stroke="{col}" stroke-width="{sw}"{dash}/>'
        )
        parts.append(_t(px, ay + ah + 15, f"{mv}", size=9.4, fill="#475569", anchor="middle"))

    for kv in (-4.5, -3.5, -2.5, -1.5, -0.5):
        py = ya(kv)
        is_cut = abs(kv + 3.5) < 1e-6
        col = "#059669" if is_cut else "#e2e8f0"
        sw = "1.1" if is_cut else "1"
        dash = ' stroke-dasharray="4,3"' if is_cut else ""
        parts.append(
            f'<line x1="{ax}" y1="{py:.1f}" x2="{ax + aw}" y2="{py:.1f}" stroke="{col}" stroke-width="{sw}"{dash}/>'
        )
        parts.append(_t(ax - 7, py + 3.5, f"{kv:.1f}", size=9.3, fill="#475569", anchor="end"))

    parts.append(
        f'<rect x="{ax}" y="{ay}" width="{aw}" height="{ah}" fill="none" stroke="#94a3b8" stroke-width="1"/>'
    )
    parts.append(
        _t(
            ax + aw / 2,
            ay + ah + 33,
            "Desalted Parent Molecular Weight (Da)  [Bos-Meinardi 500 Da Cutoff]",
            size=9.9,
            weight="600",
            fill="#334155",
            anchor="middle",
        )
    )
    parts.append(
        f'<text x="38" y="{ay + ah / 2:.1f}" transform="rotate(-90 38 {ay + ah / 2:.1f})" '
        'font-family="system-ui, -apple-system, Helvetica, Arial, sans-serif" font-size="9.9" '
        'font-weight="600" fill="#334155" style="fill:#334155;" text-anchor="middle">'
        "Potts-Guy log10 Kp (cm/h)</text>"
    )

    # 1. Plot 10 FDA-approved dermatology references as slate diamonds
    ref_labels: dict[str, tuple[float, float, str]] = {
        "RUXOLITINIB": (-8.0, -9.0, "end"),
        "TAPINAROF": (8.0, 3.0, "start"),
        "CRISABOROLE": (-8.0, 4.0, "end"),
        "MINOXIDIL": (8.0, 4.0, "start"),
        "TACROLIMUS": (-8.0, 3.0, "end"),
        "PIMECROLIMUS": (-8.0, 11.0, "end"),
    }
    for r in refs:
        d = r["descriptors"]
        cx, cy = xa(d["mw"]), ya(d["potts_guy_log10_kp_cm_h"])
        is_rux = r["drug_name"] == "RUXOLITINIB"
        sz = 5.4 if is_rux else 4.2
        fill_c = "#0f172a" if is_rux else "#64748b"
        parts.append(
            f'<polygon points="{cx:.1f},{cy - sz:.1f} {cx + sz:.1f},{cy:.1f} '
            f'{cx:.1f},{cy + sz:.1f} {cx - sz:.1f},{cy:.1f}" fill="{fill_c}" '
            'stroke="#ffffff" stroke-width="0.9" opacity="0.9"/>'
        )
        if r["drug_name"] in ref_labels:
            dx, dy, anch = ref_labels[r["drug_name"]]
            lbl = "RUXOLITINIB (cream)" if is_rux else r["drug_name"].title()
            parts.append(
                _t(
                    cx + dx,
                    cy + dy,
                    lbl,
                    size=8.4 if is_rux else 7.9,
                    weight="700" if is_rux else "500",
                    fill="#0f172a" if is_rux else "#475569",
                    anchor=anch,
                )
            )

    # 2. Plot 19 small-molecule Seal #31 leads (Emerald=Tier A, Blue=Tier B clean, Red X=Tier D KIT/Safety)
    lead_labels: dict[str, tuple[float, float, str, str]] = {
        "MAVORIXAFOR": (10.0, 4.0, "start", "MAVORIXAFOR (Tier A)"),
        "MARAVIROC": (9.0, -6.0, "start", "MARAVIROC (514 Da)"),
        "IGURATIMOD": (8.0, 12.0, "start", "IGURATIMOD (uM)"),
        "BMS-813160": (-8.0, 9.0, "end", "BMS-813160"),
        "VICRIVIROC": (0.0, -12.0, "middle", "VICRIVIROC"),
        "CENICRIVIROC": (-9.0, 4.0, "end", "CENICRIVIROC"),
        "LINIFANIB": (-9.0, 12.0, "end", "LINIFANIB (KIT!)"),
        "EDICOTINIB": (-8.0, -9.0, "end", "EDICOTINIB (KIT!)"),
        "SUNITINIB": (8.0, 4.0, "start", "SUNITINIB"),
        "BURIXAFOR": (8.0, -4.0, "start", "BURIXAFOR"),
    }
    for r in leads:
        if r["drug_type"] != "Small molecule" or not r["descriptors"]:
            continue
        d = r["descriptors"]
        cx, cy = xa(d["mw"]), ya(d["potts_guy_log10_kp_cm_h"])
        tier = r["assay_tier"]
        if tier == "TIER_A_PASSIVE_TOPICAL_NANOMOLAR_CLEAN":
            parts.append(
                f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="6.8" fill="#059669" stroke="#ffffff" stroke-width="1.4"/>'
            )
        elif tier == "TIER_D_BLOCKED_KIT_COLLISION_OR_SAFETY_KILL":
            s_x = 4.2
            parts.append(
                f'<line x1="{cx - s_x:.1f}" y1="{cy - s_x:.1f}" x2="{cx + s_x:.1f}" y2="{cy + s_x:.1f}" stroke="#dc2626" stroke-width="2.0"/>'
            )
            parts.append(
                f'<line x1="{cx - s_x:.1f}" y1="{cy + s_x:.1f}" x2="{cx + s_x:.1f}" y2="{cy - s_x:.1f}" stroke="#dc2626" stroke-width="2.0"/>'
            )
        else:
            parts.append(
                f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="4.6" fill="#2563eb" stroke="#ffffff" stroke-width="1.0" opacity="0.9"/>'
            )

        if r["drug_name"] in lead_labels:
            dx, dy, anch, txt = lead_labels[r["drug_name"]]
            lcol = (
                "#065f46"
                if tier == "TIER_A_PASSIVE_TOPICAL_NANOMOLAR_CLEAN"
                else (
                    "#b91c1c"
                    if tier == "TIER_D_BLOCKED_KIT_COLLISION_OR_SAFETY_KILL"
                    else "#1e40af"
                )
            )
            parts.append(
                _t(
                    cx + dx,
                    cy + dy,
                    txt,
                    size=8.6 if tier == "TIER_A_PASSIVE_TOPICAL_NANOMOLAR_CLEAN" else 8.0,
                    weight="700",
                    fill=lcol,
                    anchor=anch,
                )
            )

    # Compact Panel A legend at bottom
    parts.append(
        _t(
            38,
            489,
            "Legend:  \u25c6 FDA derm ref (n=10)   \u25cf Tier A passive clean   \u25cf Tier B enhanced/uM clean   \u2715 Tier D KIT/safety killed   (10 biologics: >1.8-150 kDa)",
            size=8.6,
            fill="#475569",
        )
    )

    # =========================================================================
    # PANEL B: ChEMBL 37 On-Target Potency vs. Biochemical KIT Collision (P2, P3a, P3b)
    # =========================================================================
    parts.append(
        _t(
            748,
            116,
            "B. ChEMBL 37 Potency vs. Biochemical KIT Collisions (P2/P3a/P3b PASS)",
            size=13.5,
            weight="700",
            fill="#0f172a",
        )
    )
    parts.append(
        _t(
            748,
            134,
            f"6/6 assayed CSF1R TKIs hit human KIT (pChEMBL 7.7-9.7) vs 0/12 non-kinase leads (Fisher p={p3b['fisher_p_greater']:.1e})",
            size=9.7,
            fill="#475569",
        )
    )

    b_order = [
        ("SUNITINIB", "SUNITINIB (CSF1R, +hERG)", "TKI_CTRL"),
        ("LINIFANIB", "LINIFANIB (CSF1R, HIDDEN!)", "TKI_HIDDEN"),
        ("PAZOPANIB", "PAZOPANIB (CSF1R)", "TKI_CTRL"),
        ("VATALANIB", "VATALANIB (CSF1R)", "TKI_CTRL"),
        ("PEXIDARTINIB", "PEXIDARTINIB (CSF1R)", "TKI_CTRL"),
        ("EDICOTINIB", "EDICOTINIB (CSF1R, HIDDEN!)", "TKI_HIDDEN"),
        ("AZD5672", "AZD5672 (CCR5)", "CLEAN_SM"),
        ("MARAVIROC", "MARAVIROC (CCR5, Appr.)", "CLEAN_SM"),
        ("VICRIVIROC", "VICRIVIROC (CCR5)", "CLEAN_SM"),
        ("CENICRIVIROC", "CENICRIVIROC (CCR5)", "CLEAN_SM"),
        ("BMS-813160", "BMS-813160 (CCR5, <500 Da)", "CLEAN_SM"),
        ("MAVORIXAFOR", "MAVORIXAFOR (CXCR4, Tier A)", "TIER_A"),
        ("IGURATIMOD", "IGURATIMOD (MIF, Weak uM)", "WEAK_UM"),
    ]
    bx0, by0, bw_p, bh_p = 918, 156, 476, 276
    p_lo, p_hi = 4.0, 11.5

    def xb(pv: float) -> float:
        return bx0 + (min(max(pv, p_lo), p_hi) - p_lo) / (p_hi - p_lo) * bw_p

    for pv in (4, 5, 6, 6.5, 7, 8, 9, 10):
        px = xb(pv)
        is_kit_cut = abs(pv - 6.5) < 1e-6
        is_nm_cut = pv == 7
        if is_kit_cut:
            parts.append(
                f'<line x1="{px:.1f}" y1="{by0}" x2="{px:.1f}" y2="{by0 + bh_p}" stroke="#dc2626" stroke-width="1.1" stroke-dasharray="3,3"/>'
            )
        elif is_nm_cut:
            parts.append(
                f'<line x1="{px:.1f}" y1="{by0}" x2="{px:.1f}" y2="{by0 + bh_p}" stroke="#059669" stroke-width="1.2" stroke-dasharray="4,3"/>'
            )
            parts.append(
                _t(
                    px,
                    by0 + bh_p + 14,
                    "7.0",
                    size=9.2,
                    weight="700",
                    fill="#047857",
                    anchor="middle",
                )
            )
        else:
            parts.append(
                f'<line x1="{px:.1f}" y1="{by0}" x2="{px:.1f}" y2="{by0 + bh_p}" stroke="#e2e8f0" stroke-width="1"/>'
            )
            parts.append(
                _t(px, by0 + bh_p + 14, f"{pv}", size=9.2, fill="#475569", anchor="middle")
            )

    parts.append(
        f'<rect x="{bx0}" y="{by0}" width="{bw_p}" height="{bh_p}" fill="none" stroke="#94a3b8" stroke-width="1"/>'
    )
    parts.append(
        _t(
            bx0 + bw_p / 2,
            by0 + bh_p + 32,
            "ChEMBL 37 Human SINGLE PROTEIN pChEMBL (-log10 M)  [7.0 = 100 nM | 6.5 = KIT Kill]",
            size=9.5,
            weight="600",
            fill="#334155",
            anchor="middle",
        )
    )

    row_hb = bh_p / len(b_order)
    for idx, (dname, lbl, cat) in enumerate(b_order):
        ymid = by0 + (idx + 0.5) * row_hb
        if idx == 6:
            parts.append(
                f'<line x1="744" y1="{ymid - row_hb / 2:.1f}" x2="{bx0 + bw_p}" y2="{ymid - row_hb / 2:.1f}" stroke="#94a3b8" stroke-width="1.2" stroke-dasharray="4,3"/>'
            )
        rec = by_name[dname]
        c = rec["chembl_potency_selectivity"]
        on_p = float(c["on_target_median_pchembl"])
        kit_p = c["counter_screen"]["KIT"]["max_pchembl"]

        lbl_col = (
            "#991b1b"
            if cat == "TKI_HIDDEN"
            else ("#065f46" if cat == "TIER_A" else ("#92400e" if cat == "WEAK_UM" else "#1e293b"))
        )
        parts.append(
            _t(
                bx0 - 8,
                ymid + 3.2,
                lbl,
                size=8.6,
                weight="700" if cat in ("TKI_HIDDEN", "TIER_A", "WEAK_UM") else "600",
                fill=lbl_col,
                anchor="end",
            )
        )

        # On-target bar (top half if KIT present, full bar if clean)
        on_col = "#059669" if cat == "TIER_A" else ("#d97706" if cat == "WEAK_UM" else "#2563eb")
        if kit_p is not None:
            bh_sub = row_hb * 0.34
            parts.append(
                f'<rect x="{bx0}" y="{ymid - bh_sub - 0.6:.1f}" width="{max(xb(on_p) - bx0, 3.0):.1f}" height="{bh_sub:.1f}" rx="1.8" fill="{on_col}" opacity="0.85"/>'
            )
            parts.append(
                f'<rect x="{bx0}" y="{ymid + 0.6:.1f}" width="{max(xb(float(kit_p)) - bx0, 3.0):.1f}" height="{bh_sub:.1f}" rx="1.8" fill="#dc2626" opacity="0.92"/>'
            )
            x_end = max(xb(on_p), xb(float(kit_p))) + 5.0
            parts.append(
                _t(
                    x_end,
                    ymid + 3.2,
                    f"{on_p:.2f} / KIT {float(kit_p):.2f}",
                    size=8.0,
                    weight="700",
                    fill="#b91c1c",
                )
            )
        else:
            bh_full = row_hb * 0.56
            parts.append(
                f'<rect x="{bx0}" y="{ymid - bh_full / 2:.1f}" width="{max(xb(on_p) - bx0, 3.0):.1f}" height="{bh_full:.1f}" rx="2.2" fill="{on_col}" opacity="0.9"/>'
            )
            nm_val = c["on_target_median_ic50_nm"]
            unit_txt = f"{nm_val / 1000.0:.1f} uM" if nm_val >= 1000.0 else f"{nm_val:.1f} nM"
            parts.append(
                _t(
                    xb(on_p) + 6.0,
                    ymid + 3.2,
                    f"{on_p:.2f} ({unit_txt}) \u00b7 0 KIT",
                    size=8.0,
                    weight="700" if cat in ("TIER_A", "WEAK_UM") else "600",
                    fill=lbl_col,
                )
            )

    parts.append(
        _t(
            748,
            489,
            "Bars: Blue/Green/Amber = intended escape target median pChEMBL; Red = human KIT max pChEMBL (hidden catches: LINIFANIB 8.77, EDICOTINIB 7.70).",
            size=8.5,
            fill="#475569",
        )
    )

    # =========================================================================
    # PANEL C: Human Skin Target Engagement & Melanocyte Exposure Safety (P4 PASS)
    # =========================================================================
    parts.append(
        _t(
            38,
            546,
            "C. Human Vitiligo Skin Border, Melanocyte Exposure & JAK1-KD Retention (P4 PASS)",
            size=13.5,
            weight="700",
            fill="#0f172a",
        )
    )
    parts.append(
        _t(
            38,
            564,
            "5/6 drug targets pass P4; MIF is expressed in 72.4% of human skin melanocytes (sole MELANOCYTE_EXPOSURE_WATCH)",
            size=9.7,
            fill="#475569",
        )
    )

    c_genes = [
        ("CXCR4", "CXCR4 (MAVORIXAFOR)"),
        ("CSF1R", "CSF1R (AXATILIMAB)"),
        ("IL2RG", "IL2RG (BASILIXIMAB)"),
        ("IFNG", "IFNG (EMAPALUMAB)"),
        ("CCR5", "CCR5 (MARAVIROC)"),
        ("MIF", "MIF (IGURATIMOD)"),
    ]

    # Column headers for 3-track compact visual table inside Panel C
    cy_hdr = 594
    parts.append(_t(40, cy_hdr, "Escape Target", size=9.1, weight="700", fill="#334155"))
    parts.append(_t(200, cy_hdr, "GSE311770 Border", size=9.0, weight="700", fill="#334155"))
    parts.append(_t(345, cy_hdr, "GSE298871 Mel %+", size=9.0, weight="700", fill="#334155"))
    parts.append(
        _t(500, cy_hdr, "GSE234070 JAK1-KD Retained", size=9.0, weight="700", fill="#334155")
    )
    parts.append('<line x1="38" y1="602" x2="692" y2="602" stroke="#94a3b8" stroke-width="1"/>')

    cy0 = 626.0
    cdy = 43.0
    # 60% dashed reference line on JAK1-KD retention bar track (x=500..660 -> 0%..180%)
    x_ret0, w_ret = 500.0, 148.0
    x_ret60 = x_ret0 + (60.0 / 180.0) * w_ret
    parts.append(
        f'<line x1="{x_ret60:.1f}" y1="605" x2="{x_ret60:.1f}" y2="{cy0 + 5.5 * cdy:.1f}" stroke="#64748b" stroke-width="1.1" stroke-dasharray="3,3"/>'
    )

    for i, (sym, lbl) in enumerate(c_genes):
        ry = cy0 + i * cdy
        if i % 2 == 1:
            parts.append(
                f'<rect x="38" y="{ry - 21:.1f}" width="654" height="{cdy:.1f}" fill="#f8fafc"/>'
            )
        g = skin_genes[sym]
        mel_pct = float(g["gse298871_by_lineage"]["Melanocyte"]["pct_positive"])
        det_pct = float(g["gse311770_pl_ls_pct_ge_1cpm"])
        ret_pct = float(g["gse234070_jak1_kd_retained_pct"])
        watch = bool(g["melanocyte_direct_exposure_watch"])

        parts.append(
            _t(
                40,
                ry + 3,
                lbl,
                size=9.3,
                weight="700",
                fill="#991b1b" if watch else "#0f172a",
            )
        )

        # Track 1: GSE311770 % >= 1 CPM (x=200..310)
        w1 = max((det_pct / 100.0) * 86.0, 2.5)
        c1 = "#2563eb" if det_pct >= 50.0 else "#94a3b8"
        parts.append(
            f'<rect x="200" y="{ry - 7:.1f}" width="{w1:.1f}" height="14" rx="2.5" fill="{c1}" opacity="0.88"/>'
        )
        parts.append(
            _t(200 + w1 + 5, ry + 3.5, f"{det_pct:.0f}%", size=8.6, weight="600", fill="#334155")
        )

        # Track 2: GSE298871 Melanocyte %+ (x=345..455)
        w2 = max((mel_pct / 100.0) * 92.0, 2.5)
        c2 = "#dc2626" if watch else "#059669"
        parts.append(
            f'<rect x="345" y="{ry - 7:.1f}" width="{w2:.1f}" height="14" rx="2.5" fill="{c2}" opacity="0.9"/>'
        )
        m_txt = f"{mel_pct:.1f}% WATCH!" if watch else "0.0% clean"
        parts.append(
            _t(
                345 + w2 + 5,
                ry + 3.5,
                m_txt,
                size=8.6,
                weight="700" if watch else "600",
                fill="#b91c1c" if watch else "#047857",
            )
        )

        # Track 3: GSE234070 JAK1-KD retained % (x=500..648, max 180%)
        w3 = max((min(ret_pct, 180.0) / 180.0) * w_ret, 3.0)
        c3 = "#059669" if ret_pct >= 60.0 else "#f59e0b"
        parts.append(
            f'<rect x="{x_ret0:.1f}" y="{ry - 7:.1f}" width="{w3:.1f}" height="14" rx="2.5" fill="{c3}" opacity="0.88"/>'
        )
        bg_pill = "#f8fafc" if i % 2 == 1 else "#ffffff"
        parts.append(
            f'<rect x="{x_ret0 + w3 + 3:.1f}" y="{ry - 7:.1f}" width="32" height="14" rx="2" fill="{bg_pill}"/>'
        )
        parts.append(
            _t(
                x_ret0 + w3 + 5,
                ry + 3.5,
                f"{ret_pct:.0f}%",
                size=8.6,
                weight="700",
                fill="#065f46" if ret_pct >= 60.0 else "#92400e",
            )
        )

    parts.append(
        '<rect x="38" y="874" width="654" height="50" rx="6" fill="#fffbeb" stroke="#fde68a" stroke-width="1"/>'
    )
    parts.append(
        _t(
            50,
            894,
            "Key Tissue Safety Distinction: CXCR4 (98% border, 0% Mel, 158% retained) & CSF1R (100% border, 0% Mel, 148% retained) are",
            size=8.9,
            weight="600",
            fill="#92400e",
        )
    )
    parts.append(
        _t(
            50,
            911,
            "strictly immune-compartment targets; MIF (72.4% Mel + 22.4% CD74) demands Stage-1 HEM toxicity counter-screening.",
            size=8.9,
            fill="#78350f",
        )
    )

    # =========================================================================
    # PANEL D: Unified Apache-2.0 Preclinical Assay-Ready Portfolio (VAL-NICHE-2026-V1)
    # =========================================================================
    parts.append(
        _t(
            748,
            546,
            "D. Apache-2.0 Assay-Ready Lead Portfolio: VAL-NICHE-2026-V1 (P5 PASS)",
            size=13.5,
            weight="700",
            fill="#0f172a",
        )
    )
    parts.append(
        _t(
            748,
            564,
            "5 clean JAK1-escape circuits matched to delivery route & 10x ChEMBL IC50 screening concentration (< perturbation_in_vitro)",
            size=9.7,
            fill="#475569",
        )
    )

    d_rows = [
        (
            "CXCL12->CXCR4",
            "Tier A",
            "#059669",
            "MAVORIXAFOR (Appr.)",
            "Passive topical",
            "229 nM (10x 22.9 nM) \u00b7 0% Mel",
        ),
        (
            "CCL5->CCR5",
            "Tier B",
            "#2563eb",
            "MARAVIROC (Appr.)",
            "Enhanced top.",
            "12.9 nM (10x 1.3 nM) \u00b7 0/2,732 pigm.",
        ),
        (
            "CCL5->CCR5",
            "Tier B",
            "#2563eb",
            "BMS-813160 (Ph2)",
            "Enhanced top.",
            "36.3 nM (<500 Da dual CCR2/5)",
        ),
        (
            "CCL5->CCR5",
            "Tier C",
            "#7c3aed",
            "LERONLIMAB (Ph3)",
            "Intralesional",
            "10 ug/mL mAb \u00b7 0/543 CT.gov pigm.",
        ),
        (
            "CSF1->CSF1R",
            "Tier C",
            "#7c3aed",
            "AXATILIMAB (Appr.)",
            "Intralesional",
            "10 ug/mL mAb \u00b7 0/279 pigm., 0 KIT",
        ),
        (
            "IFNG->IFNGR1",
            "Tier C",
            "#7c3aed",
            "EMAPALUMAB (Appr.)",
            "Intralesional",
            "10 ug/mL mAb \u00b7 0/202 pigm., 0% Mel",
        ),
        (
            "IL2RG (Matrix)",
            "Tier C",
            "#7c3aed",
            "BASILIXIMAB (Appr.)",
            "Intralesional",
            "10 ug/mL mAb \u00b7 0/2,346 pigm.",
        ),
        (
            "MIF->CD74",
            "Watch",
            "#d97706",
            "IGURATIMOD (Appr.)",
            "Oral / Enh. top.",
            "Weak 6.8 uM + 72.4% Mel MIF watch",
        ),
        (
            "CSF1R TKIs (7)",
            "Tier D",
            "#dc2626",
            "LINIFANIB, EDICOT. +5",
            "BLOCKED",
            "6/6 assayed hit KIT (7.7-9.7)",
        ),
        (
            "CCR5 (Halt)",
            "Tier D",
            "#dc2626",
            "APLAVIROC HCl (Ph3)",
            "BLOCKED",
            "Phase 3 severe hepatotoxicity halt",
        ),
    ]

    dhdr_y = 594
    parts.append(_t(746, dhdr_y, "Circuit", size=9.0, weight="700", fill="#334155"))
    parts.append(_t(862, dhdr_y, "Tier", size=9.0, weight="700", fill="#334155", anchor="middle"))
    parts.append(_t(902, dhdr_y, "Clinical Candidate", size=9.0, weight="700", fill="#334155"))
    parts.append(_t(1056, dhdr_y, "Delivery Route", size=9.0, weight="700", fill="#334155"))
    parts.append(
        _t(1152, dhdr_y, "10x Screen Conc. & Safety Note", size=9.0, weight="700", fill="#334155")
    )
    parts.append('<line x1="744" y1="602" x2="1404" y2="602" stroke="#94a3b8" stroke-width="1"/>')

    y0_d = 623.0
    dy_d = 29.0
    for i, (cid, tier_s, tcol, cand, route, note) in enumerate(d_rows):
        ry = y0_d + i * dy_d
        if i in (1, 3, 7, 8):
            parts.append(
                f'<line x1="744" y1="{ry - 14:.1f}" x2="1404" y2="{ry - 14:.1f}" stroke="#cbd5e1" stroke-width="1" stroke-dasharray="3,2"/>'
            )
        if i % 2 == 1:
            parts.append(
                f'<rect x="744" y="{ry - 13:.1f}" width="660" height="{dy_d:.1f}" fill="#f8fafc"/>'
            )
        parts.append(_t(746, ry + 3.5, cid, size=9.1, weight="700", fill="#0f172a"))
        parts.append(
            f'<rect x="836" y="{ry - 9:.1f}" width="52" height="17" rx="8" fill="{tcol}"/>'
        )
        parts.append(
            _t(862, ry + 3, tier_s, size=8.3, weight="700", fill="#ffffff", anchor="middle")
        )
        parts.append(_t(902, ry + 3.5, cand, size=8.8, weight="600", fill="#1e293b"))
        parts.append(
            _t(
                1056,
                ry + 3.5,
                route,
                size=8.6,
                weight="700" if route == "BLOCKED" else "500",
                fill="#b91c1c" if route == "BLOCKED" else "#334155",
            )
        )
        parts.append(_t(1152, ry + 3.5, note, size=8.5, fill="#475569"))

    parts.append(
        _t(
            746,
            926,
            "Apache-2.0 code & analysis; ChEMBL 37 biochemical data attributed under CC BY-SA 3.0. All candidates require ex-vivo falsification.",
            size=8.6,
            fill="#64748b",
        )
    )
    parts.append("</svg>")
    return "\n".join(parts) + "\n"


def main() -> None:
    data = json.loads(DATA_JSON.read_text(encoding="utf-8"))
    svg_text = build_svg(data)
    OUT_SVG.parent.mkdir(parents=True, exist_ok=True)
    OUT_SVG.write_text(svg_text, encoding="utf-8")
    print(f"Wrote Figure 16 SVG: {OUT_SVG} ({len(svg_text):,} bytes)")


if __name__ == "__main__":
    main()
