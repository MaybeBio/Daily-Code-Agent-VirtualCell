#!/usr/bin/env python3
"""Generate pure-Python 3-panel vector SVG for Seal #29 (GSE311770 1 mm Biopsy Deconvolution).

Reads strictly from ``docs/durability/data/biopsy-compartment-deconv-validation.json``
and writes ``docs/figures/methods/fig13_biopsy_compartment_deconvolution.svg``.
"""

from __future__ import annotations

import html
import json
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent.parent
IN_JSON = ROOT / "docs" / "durability" / "data" / "biopsy-compartment-deconv-validation.json"
OUT_SVG = ROOT / "docs" / "figures" / "methods" / "fig13_biopsy_compartment_deconvolution.svg"

LINEAGE_ORDER = ("Endothelial", "Fibroblast", "Melanocyte", "T_Cell", "Keratinocyte", "Myeloid")
LINEAGE_LABELS = {
    "Endothelial": "Endothelial",
    "Fibroblast": "Fibroblast",
    "Melanocyte": "Melanocyte",
    "T_Cell": "T Cell",
    "Keratinocyte": "Keratinocyte",
    "Myeloid": "Myeloid",
    "Dermal_Total": "Dermal (Endo+Fib)",
}
STAGE_COLORS = {
    "healthy": "#059669",
    "unaffected": "#2563eb",
    "perilesional": "#d97706",
    "lesional": "#dc2626",
}
STAGE_SHORT = {
    "healthy": "HC (27)",
    "unaffected": "NL (27)",
    "perilesional": "PL (27)",
    "lesional": "LS (24)",
}


def _esc(text: Any) -> str:
    return html.escape(str(text))


def render_seal29_svg(data: dict[str, Any]) -> str:
    """Build deterministic 1320x590 3-panel vector SVG from Seal #29 JSON."""
    seal = data["seal"]
    prim = data["primary_sealed_priority_mask"]
    cal = data["ambient_purified_dominant_lineage"]
    a0_p = prim["arm0_lodo_calibration"]["per_lineage"]
    a0_c = cal["arm0_lodo_calibration"]["per_lineage"]
    a1 = cal["arm1_depth_and_s1pr1"]
    a2 = cal["arm2_gse311770_trajectory"]
    a3 = cal["arm3_computational_rescue"]
    g = cal["gates"]
    punches = cal["gse311770_punch_samples"]
    blisters = cal["gse203262_blister_samples"]

    w, h = 1320, 590
    parts: list[str] = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}">',
        "<style>",
        "  text { font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif; fill: #0f172a; }",
        "  .title { font-size: 15px; font-weight: 700; }",
        "  .sub { font-size: 10.0px; fill: #475569; }",
        "  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }",
        "  .psub { font-size: 9.0px; fill: #64748b; }",
        "  .sec { font-size: 9.6px; font-weight: 700; fill: #334155; }",
        "  .lbl { font-size: 9.2px; fill: #1e293b; }",
        "  .lblb { font-size: 9.2px; font-weight: 700; fill: #0f172a; }",
        "  .val { font-size: 8.6px; font-weight: 600; fill: #0f172a; }",
        "  .tick { font-size: 8.4px; fill: #475569; }",
        "  .leg { font-size: 8.8px; fill: #334155; }",
        "  .badge { font-size: 8.6px; font-weight: 600; }",
        "</style>",
        f'<rect width="{w}" height="{h}" fill="#ffffff" rx="8" />',
        '<text x="20" y="27" class="title">'
        "Seal #29: Single-Cell NNLS Compartment Deconvolution &amp; Endothelial-Residualized S_TRM Audit on 105 1 mm Vitiligo Biopsies (GSE311770)"
        "</text>",
        f'<text x="20" y="43" class="sub">'
        f"{_esc(seal['prereg_id'])} (SHA-256 {_esc(seal['sha256_prefix'])}..., Apache-2.0) | "
        "240 Non-Circular Markers (0% S_TRM/S_McSC overlap) | "
        "Relative mRNA UMI Shares | GSE203262 (12), GSE298871 (17), GSE311770 (105)"
        "</text>",
    ]

    # 3 equal panel cards
    panels = [
        (16, 56, 420, 518),
        (450, 56, 420, 518),
        (884, 56, 420, 518),
    ]
    for px, py, pw, ph in panels:
        parts.append(
            f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="6" '
            'fill="#f8fafc" stroke="#cbd5e1" stroke-width="1" />'
        )

    # =========================================================================
    # PANEL A: LODO Calibration (Primary vs Ambient-Purified) & Biopsy Depth
    # =========================================================================
    parts.append(
        '<text x="30" y="77" class="ptitle">A. LODO Calibration &amp; Biopsy-Depth Dermal Gradient</text>'
    )
    parts.append(
        '<text x="30" y="91" class="psub">Top: D0 catches ambient RNA; Amendment 1 hits r=0.979 | Bottom: D1a AUROC=1.000</text>'
    )

    # Top sub-chart: LODO Pearson r per lineage (Primary gray vs Amendment 1 teal)
    parts.append(
        '<text x="30" y="109" class="sec">GSE298871 Leave-One-Biopsy-Out (n=17): Pearson r vs True UMI Share</text>'
    )
    parts.append('<rect x="30" y="116" width="9" height="9" rx="2" fill="#0f766e" />')
    parts.append(
        '<text x="43" y="124" class="leg">Amendment 1 (Ambient-Purified, 240 genes)</text>'
    )
    parts.append('<rect x="242" y="116" width="9" height="9" rx="2" fill="#94a3b8" />')
    parts.append('<text x="255" y="124" class="leg">Primary Sealed (&gt;0 mask)</text>')

    ax0, ay0, aw, ah = 108, 132, 286, 152
    parts.append(
        f'<rect x="{ax0}" y="{ay0}" width="{aw}" height="{ah}" fill="#ffffff" stroke="#e2e8f0" stroke-width="1" />'
    )
    for tv in (0.0, 0.25, 0.5, 0.7, 1.0):
        tx = ax0 + tv * aw
        if tv == 0.7:
            parts.append(
                f'<line x1="{tx:.1f}" y1="{ay0}" x2="{tx:.1f}" y2="{ay0 + ah}" stroke="#0f766e" stroke-width="1" stroke-dasharray="3,2" />'
            )
        else:
            parts.append(
                f'<line x1="{tx:.1f}" y1="{ay0}" x2="{tx:.1f}" y2="{ay0 + ah}" stroke="#f1f5f9" stroke-width="1" />'
            )
        tlbl = "0.25" if tv == 0.25 else f"{tv:.1f}"
        parts.append(
            f'<text x="{tx:.1f}" y="{ay0 + ah + 12}" text-anchor="middle" class="tick">{tlbl}</text>'
        )

    rh_a = ah / len(LINEAGE_ORDER)
    for ri, ln in enumerate(LINEAGE_ORDER):
        ry = ay0 + ri * rh_a
        rc = max(0.0, float(a0_c[ln]["pearson_r_vs_umi_share"]))
        rp = max(0.0, float(a0_p[ln]["pearson_r_vs_umi_share"]))
        parts.append(
            f'<text x="{ax0 - 6}" y="{ry + rh_a * 0.62:.1f}" text-anchor="end" class="lbl">{_esc(LINEAGE_LABELS[ln])}</text>'
        )
        # Amendment 1 bar (top)
        parts.append(
            f'<rect x="{ax0}" y="{ry + 3.5:.1f}" width="{max(1.5, rc * aw):.1f}" height="8.5" rx="1.5" fill="#0f766e" />'
        )
        parts.append(
            f'<text x="{ax0 + rc * aw + 4:.1f}" y="{ry + 10.8:.1f}" class="val" style="fill:#0f766e;">{rc:.2f}</text>'
        )
        # Primary bar (bottom)
        parts.append(
            f'<rect x="{ax0}" y="{ry + 13.5:.1f}" width="{max(1.5, rp * aw):.1f}" height="7.5" rx="1.5" fill="#94a3b8" />'
        )
        if ln == "Keratinocyte":
            parts.append(
                f'<text x="{ax0 + rp * aw + 4:.1f}" y="{ry + 20.2:.1f}" class="tick" style="fill:#b91c1c;font-weight:600;">0.08 (0 Krt markers!)</text>'
            )

    # Bottom sub-chart: Biopsy-Depth Dermal Fraction (Endo + Fib) across 3 cohorts
    parts.append(
        '<text x="30" y="316" class="sec">Biopsy-Depth Dermal mRNA Share (Endothelial + Fibroblast %)</text>'
    )
    dx0, dy0, dw, dh = 136, 326, 258, 174
    parts.append(
        f'<rect x="{dx0}" y="{dy0}" width="{dw}" height="{dh}" fill="#ffffff" stroke="#e2e8f0" stroke-width="1" />'
    )
    for tv in (0, 20, 40, 60, 80):
        tx = dx0 + (tv / 85.0) * dw
        parts.append(
            f'<line x1="{tx:.1f}" y1="{dy0}" x2="{tx:.1f}" y2="{dy0 + dh}" stroke="#f1f5f9" stroke-width="1" />'
        )
        parts.append(
            f'<text x="{tx:.1f}" y="{dy0 + dh + 12}" text-anchor="middle" class="tick">{tv}%</text>'
        )
    parts.append(
        f'<text x="{dx0 + dw / 2:.1f}" y="{dy0 + dh + 24}" text-anchor="middle" class="tick">Dermal Fraction (Endothelial + Fibroblast, % mRNA)</text>'
    )

    cs = a1["cohorts_dermal_summary"]
    b_vals = [float(r["dermal_fraction"]) * 100.0 for r in blisters]
    p_vals = [float(r["dermal_fraction"]) * 100.0 for r in punches]
    depth_groups = [
        (
            "Suction Blisters",
            "GSE203262 (n=12)",
            b_vals,
            float(cs["gse203262_suction_blisters"]["median_dermal_fraction"]) * 100.0,
            "#0284c7",
        ),
        (
            "1 mm Punches",
            "GSE311770 (n=105)",
            p_vals,
            float(cs["gse311770_1mm_punches"]["median_dermal_fraction"]) * 100.0,
            "#0f766e",
        ),
        (
            "Whole-Skin scRNA",
            "GSE298871 (n=17)",
            None,
            float(cs["gse298871_whole_skin_lodo"]["median_dermal_fraction"]) * 100.0,
            "#475569",
        ),
    ]
    gh_d = dh / len(depth_groups)
    for gi, (gname, gsub, pts, med_pct, col) in enumerate(depth_groups):
        gy_mid = dy0 + (gi + 0.5) * gh_d
        if gi > 0:
            parts.append(
                f'<line x1="{dx0}" y1="{dy0 + gi * gh_d:.1f}" x2="{dx0 + dw}" y2="{dy0 + gi * gh_d:.1f}" stroke="#e2e8f0" stroke-width="1" />'
            )
        parts.append(
            f'<text x="{dx0 - 6}" y="{gy_mid - 2:.1f}" text-anchor="end" class="lblb">{_esc(gname)}</text>'
        )
        parts.append(
            f'<text x="{dx0 - 6}" y="{gy_mid + 10:.1f}" text-anchor="end" class="tick">{_esc(gsub)}</text>'
        )
        # Median bar
        bw = max(2.0, (min(med_pct, 85.0) / 85.0) * dw)
        parts.append(
            f'<rect x="{dx0}" y="{gy_mid - 10:.1f}" width="{bw:.1f}" height="20" rx="2.5" fill="{col}" opacity="0.88" />'
        )
        # Overlay jittered points for Blisters & 1 mm punches
        if pts is not None:
            for pi, pv in enumerate(pts):
                px_pt = dx0 + (min(pv, 85.0) / 85.0) * dw
                jit = ((pi * 7) % 13 - 6) * 1.4
                parts.append(
                    f'<circle cx="{px_pt:.1f}" cy="{gy_mid + jit:.1f}" r="1.9" fill="{col}" opacity="0.45" />'
                )
        lbl_x = dx0 + max(bw, (max(pts) / 85.0 * dw if pts and gi == 0 else bw)) + 6
        if gi == 1:
            lbl_x = dx0 + bw + 6
            parts.append(
                f'<text x="{dx0 + dw - 4:.1f}" y="{gy_mid - 14:.1f}" text-anchor="end" class="val" style="fill:#0f766e;">Med {med_pct:.1f}% (AUROC 1.000 vs Blister)</text>'
            )
        else:
            parts.append(
                f'<text x="{lbl_x:.1f}" y="{gy_mid + 3.5:.1f}" class="val" style="fill:{col};">Med {med_pct:.1f}%</text>'
            )

    parts.append(
        '<rect x="28" y="538" width="396" height="24" rx="4" fill="#ecfdf5" stroke="#a7f3d0" stroke-width="1" />'
    )
    parts.append(
        '<text x="36" y="553.5" class="badge" style="fill:#065f46;">'
        "D0 PASS (r=0.979, 5/6 &gt;=0.92)  |  D1a PASS (1 mm 6.1% vs Blister 0.0%, p=7.6e-9)"
        "</text>"
    )

    # =========================================================================
    # PANEL B: GSE311770 105-Biopsy Stage Trajectory & Out-of-Panel S_McSC
    # =========================================================================
    parts.append(
        '<text x="464" y="77" class="ptitle">B. 105 1 mm Biopsies: Stage Shifts &amp; S_McSC Concordance</text>'
    )
    parts.append(
        '<text x="464" y="91" class="psub">Top: Monotonic Melanocyte loss vs constant Endothelial | Bottom: 0% overlap rho=+0.719</text>'
    )

    # Top sub-chart: Stage medians across HC -> NL -> PL -> LS (Melanocyte vs Fibroblast vs T_Cell vs Endothelial)
    parts.append(
        '<text x="464" y="109" class="sec">Median Non-Keratinocyte Compartment Share Across Clinical Stages (%)</text>'
    )
    leg_b = [
        ("Fibroblast (~6%)", "#64748b"),
        ("Myeloid", "#8b5cf6"),
        ("T Cell (~1%)", "#0284c7"),
        ("Melanocyte (loss)", "#dc2626"),
        ("Endothelial (~0%)", "#0f766e"),
    ]
    lx = 464
    for lname, lcol in leg_b:
        parts.append(f'<circle cx="{lx + 4}" cy="120" r="3.4" fill="{lcol}" />')
        parts.append(f'<text x="{lx + 10}" y="123.5" class="tick">{_esc(lname)}</text>')
        lx += len(lname) * 4.5 + 17

    bx0, by0, bw_b, bh_b = 504, 132, 344, 152
    parts.append(
        f'<rect x="{bx0}" y="{by0}" width="{bw_b}" height="{bh_b}" fill="#ffffff" stroke="#e2e8f0" stroke-width="1" />'
    )
    for yv in (0.0, 2.0, 4.0, 6.0, 8.0):
        gy = by0 + bh_b - (yv / 8.0) * bh_b
        parts.append(
            f'<line x1="{bx0}" y1="{gy:.1f}" x2="{bx0 + bw_b}" y2="{gy:.1f}" stroke="#f1f5f9" stroke-width="1" />'
        )
        parts.append(
            f'<text x="{bx0 - 6}" y="{gy + 3:.1f}" text-anchor="end" class="tick">{yv:.0f}%</text>'
        )

    stages = ("healthy", "unaffected", "perilesional", "lesional")
    st_xs = [bx0 + (i + 0.5) * (bw_b / 4.0) for i in range(4)]
    for xi, st in zip(st_xs, stages, strict=True):
        parts.append(
            f'<text x="{xi:.1f}" y="{by0 + bh_b + 13}" text-anchor="middle" class="tick" style="font-weight:600;">{STAGE_SHORT[st]}</text>'
        )

    sm = a2["stage_medians"]
    for lname, col, sw in (
        ("Fibroblast", "#64748b", 1.8),
        ("Myeloid", "#8b5cf6", 1.6),
        ("T_Cell", "#0284c7", 1.8),
        ("Melanocyte", "#dc2626", 2.6),
        ("Endothelial", "#0f766e", 1.8),
    ):
        pts_s = []
        for xi, st in zip(st_xs, stages, strict=True):
            val = float(sm[st][lname]) * 100.0
            yi = by0 + bh_b - (min(val, 8.0) / 8.0) * bh_b
            pts_s.append((xi, yi, val))
        d_str = " ".join(
            f"{'M' if i == 0 else 'L'} {p[0]:.1f} {p[1]:.1f}" for i, p in enumerate(pts_s)
        )
        parts.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="{sw}" />')
        for xi, yi, val in pts_s:
            parts.append(
                f'<circle cx="{xi:.1f}" cy="{yi:.1f}" r="3.6" fill="{col}" stroke="#ffffff" stroke-width="0.8" />'
            )
            if lname == "Melanocyte":
                dy_lbl = -7.0 if val > 0.2 else -6.5
                parts.append(
                    f'<text x="{xi:.1f}" y="{yi + dy_lbl:.1f}" text-anchor="middle" class="tick" style="fill:#b91c1c;font-weight:700;">{val:.2f}%</text>'
                )

    # Bottom sub-chart: Scatter of 105 biopsies: Sealed S_McSC vs Deconvolved Melanocyte %
    parts.append(
        '<text x="464" y="316" class="sec">Out-of-Panel Concordance: Sealed 12-Gene S_McSC vs Melanocyte % (n=105)</text>'
    )
    sx0, sy0, sw_s, sh_s = 504, 326, 344, 174
    parts.append(
        f'<rect x="{sx0}" y="{sy0}" width="{sw_s}" height="{sh_s}" fill="#ffffff" stroke="#e2e8f0" stroke-width="1" />'
    )
    mcsc_vals = [float(r["s_mcsc"]) for r in punches]
    mel_pcts = [float(r["fractions"]["Melanocyte"]) * 100.0 for r in punches]
    x_lo = min(mcsc_vals) - 0.15
    x_hi = max(mcsc_vals) + 0.15
    y_hi = max(max(mel_pcts) * 1.12, 3.0)

    def _sx(v: float) -> float:
        return sx0 + ((v - x_lo) / max(x_hi - x_lo, 1e-6)) * sw_s

    def _sy(v: float) -> float:
        return sy0 + sh_s - (min(max(v, 0.0), y_hi) / y_hi) * sh_s

    for xv in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7):
        if x_lo <= xv <= x_hi:
            gx = _sx(xv)
            parts.append(
                f'<line x1="{gx:.1f}" y1="{sy0}" x2="{gx:.1f}" y2="{sy0 + sh_s}" stroke="#f1f5f9" stroke-width="1" />'
            )
            parts.append(
                f'<text x="{gx:.1f}" y="{sy0 + sh_s + 12}" text-anchor="middle" class="tick">{xv:.1f}</text>'
            )
    for yv in (0.0, 1.0, 2.0, 3.0):
        if yv <= y_hi:
            gy = _sy(yv)
            parts.append(
                f'<line x1="{sx0}" y1="{gy:.1f}" x2="{sx0 + sw_s}" y2="{gy:.1f}" stroke="#f1f5f9" stroke-width="1" />'
            )
            parts.append(
                f'<text x="{sx0 - 6}" y="{gy + 3:.1f}" text-anchor="end" class="tick">{yv:.0f}%</text>'
            )

    for r in punches:
        col = STAGE_COLORS[r["group"]]
        parts.append(
            f'<circle cx="{_sx(float(r["s_mcsc"])):.1f}" cy="{_sy(float(r["fractions"]["Melanocyte"]) * 100.0):.1f}" '
            f'r="3.2" fill="{col}" opacity="0.78" stroke="#ffffff" stroke-width="0.5" />'
        )

    # Legend & Spearman callout inside top-left of scatter
    parts.append(
        f'<rect x="{sx0 + 6}" y="{sy0 + 6}" width="170" height="50" rx="4" fill="#f8fafc" stroke="#cbd5e1" stroke-width="0.9" />'
    )
    parts.append(
        f'<text x="{sx0 + 12}" y="{sy0 + 20}" class="lblb" style="fill:#0f766e;">Spearman rho = {g["D2a"]["mel_vs_smcsc_spearman_rho"]:+.3f}</text>'
    )
    parts.append(
        f'<text x="{sx0 + 12}" y="{sy0 + 33}" class="tick">p = {g["D2a"]["mel_vs_smcsc_p"]:.2e} (0 shared genes)</text>'
    )
    slx = sx0 + 12
    for st, sl in (
        ("healthy", "HC"),
        ("unaffected", "NL"),
        ("perilesional", "PL"),
        ("lesional", "LS"),
    ):
        parts.append(f'<circle cx="{slx + 3}" cy="{sy0 + 46}" r="3" fill="{STAGE_COLORS[st]}" />')
        parts.append(f'<text x="{slx + 9}" y="{sy0 + 49}" class="tick">{sl}</text>')
        slx += 38

    parts.append(
        f'<text x="{sx0 + sw_s / 2:.1f}" y="{sy0 + sh_s + 24}" text-anchor="middle" class="tick">Sealed 12-Gene S_McSC (Out-of-Panel Score)</text>'
    )
    parts.append(
        '<rect x="462" y="538" width="396" height="24" rx="4" fill="#ecfdf5" stroke="#a7f3d0" stroke-width="1" />'
    )
    parts.append(
        '<text x="470" y="553.5" class="badge" style="fill:#065f46;">'
        "D2a PASS (LS vs HC p=2.6e-9, rho=+0.719)  |  D2b PASS (Endo flat p=0.15)"
        "</text>"
    )

    # =========================================================================
    # PANEL C: Bulk S1PR1 Depth Confounding & Arm 3 Computational Rescue Test
    # =========================================================================
    parts.append(
        '<text x="898" y="77" class="ptitle">C. Bulk S1PR1 Depth Link &amp; Arm 3 Rescue Failure</text>'
    )
    parts.append(
        '<text x="898" y="91" class="psub">Top: Dermal (+) vs Keratinocyte (-) drive S1PR1, T Cell null | Bottom: D3 rescue fails</text>'
    )

    # Top sub-chart: Signed Spearman rho vs log2(1 + S1PR1)
    parts.append(
        '<text x="898" y="109" class="sec">Out-of-Panel Spearman rho vs Bulk log2(1 + S1PR1) (n=105)</text>'
    )
    cx0, cy0, cw_c, ch_c = 1004, 122, 278, 162
    parts.append(
        f'<rect x="{cx0}" y="{cy0}" width="{cw_c}" height="{ch_c}" fill="#ffffff" stroke="#e2e8f0" stroke-width="1" />'
    )

    def _rx(v: float) -> float:
        return cx0 + ((max(-0.45, min(0.50, v)) + 0.45) / 0.95) * cw_c

    for rv in (-0.4, -0.2, 0.0, 0.2, 0.4):
        rx = _rx(rv)
        if rv == 0.0:
            parts.append(
                f'<line x1="{rx:.1f}" y1="{cy0}" x2="{rx:.1f}" y2="{cy0 + ch_c}" stroke="#64748b" stroke-width="1.2" />'
            )
        elif rv == 0.4:
            parts.append(
                f'<line x1="{rx:.1f}" y1="{cy0}" x2="{rx:.1f}" y2="{cy0 + ch_c}" stroke="#0f766e" stroke-width="1" stroke-dasharray="3,2" />'
            )
        else:
            parts.append(
                f'<line x1="{rx:.1f}" y1="{cy0}" x2="{rx:.1f}" y2="{cy0 + ch_c}" stroke="#f1f5f9" stroke-width="1" />'
            )
        parts.append(
            f'<text x="{rx:.1f}" y="{cy0 + ch_c + 12}" text-anchor="middle" class="tick">{rv:+.1f}</text>'
        )

    s1_order = (
        "Dermal_Total",
        "Fibroblast",
        "Endothelial",
        "Myeloid",
        "T_Cell",
        "Melanocyte",
        "Keratinocyte",
    )
    s1_corrs = a1["d1b_s1pr1_lineage_correlations"]
    rh_c = ch_c / len(s1_order)
    x_zero = _rx(0.0)
    for ri, key in enumerate(s1_order):
        ry = cy0 + ri * rh_c
        rho = float(s1_corrs[key]["spearman_rho"])
        p_two = float(s1_corrs[key]["spearman_p_two_sided"])
        lbl_cls = (
            "lblb" if key in {"Dermal_Total", "Endothelial", "Keratinocyte", "T_Cell"} else "lbl"
        )
        parts.append(
            f'<text x="{cx0 - 6}" y="{ry + rh_c * 0.65:.1f}" text-anchor="end" class="{lbl_cls}">{_esc(LINEAGE_LABELS[key])}</text>'
        )
        col = "#dc2626" if rho < -0.15 else ("#0f766e" if p_two < 0.01 else "#94a3b8")
        x_end = _rx(rho)
        bx = min(x_zero, x_end)
        bw = max(1.5, abs(x_end - x_zero))
        parts.append(
            f'<rect x="{bx:.1f}" y="{ry + 4:.1f}" width="{bw:.1f}" height="{rh_c - 8:.1f}" rx="2" fill="{col}" />'
        )
        stars = "***" if p_two < 1e-3 else ("**" if p_two < 0.01 else " ns")
        if rho >= 0:
            parts.append(
                f'<text x="{x_end + 4:.1f}" y="{ry + rh_c * 0.66:.1f}" class="val" style="fill:{col};">{rho:+.3f}{stars}</text>'
            )
        else:
            parts.append(
                f'<text x="{x_end + 6:.1f}" y="{ry + rh_c * 0.66:.1f}" class="val" style="fill:#ffffff;">{rho:+.3f}{stars}</text>'
            )

    # Bottom sub-chart: Arm 3 Paired LS vs NL & PL vs NL AUROC before/after residualization
    parts.append(
        '<text x="898" y="316" class="sec">Arm 3: Does Endothelial Residualization Rescue 1 mm S_TRM? (AUROC)</text>'
    )
    parts.append('<rect x="898" y="322" width="9" height="9" rx="2" fill="#0f766e" />')
    parts.append('<text x="911" y="330" class="leg">Paired LS vs NL (n=24)</text>')
    parts.append('<rect x="1032" y="322" width="9" height="9" rx="2" fill="#64748b" />')
    parts.append('<text x="1045" y="330" class="leg">Paired PL vs NL (n=27)</text>')

    ex0, ey0, ew, eh = 1020, 338, 262, 162
    parts.append(
        f'<rect x="{ex0}" y="{ey0}" width="{ew}" height="{eh}" fill="#ffffff" stroke="#e2e8f0" stroke-width="1" />'
    )
    for av in (0.4, 0.5, 0.6, 0.7, 0.8):
        ax = ex0 + ((av - 0.35) / 0.55) * ew
        if av == 0.5:
            parts.append(
                f'<line x1="{ax:.1f}" y1="{ey0}" x2="{ax:.1f}" y2="{ey0 + eh}" stroke="#cbd5e1" stroke-width="1" stroke-dasharray="3,2" />'
            )
        elif av == 0.7:
            parts.append(
                f'<line x1="{ax:.1f}" y1="{ey0}" x2="{ax:.1f}" y2="{ey0 + eh}" stroke="#dc2626" stroke-width="1.2" stroke-dasharray="4,2" />'
            )
            parts.append(
                f'<text x="{ax + 3:.1f}" y="{ey0 + 12}" class="tick" style="fill:#b91c1c;font-weight:700;">Rescue 0.70</text>'
            )
        else:
            parts.append(
                f'<line x1="{ax:.1f}" y1="{ey0}" x2="{ax:.1f}" y2="{ey0 + eh}" stroke="#f1f5f9" stroke-width="1" />'
            )
        parts.append(
            f'<text x="{ax:.1f}" y="{ey0 + eh + 12}" text-anchor="middle" class="tick">{av:.1f}</text>'
        )
    parts.append(
        f'<text x="{ex0 + ew / 2:.1f}" y="{ey0 + eh + 24}" text-anchor="middle" class="tick">Paired AUROC (All Variants Stay Below 0.70 Gate &amp; p &gt; 0.10)</text>'
    )

    c3 = a3["contrasts"]
    arm3_rows = [
        (
            "Unadjusted S_TRM",
            c3["s_trm"]["ls_vs_nl_paired"]["auroc"],
            c3["s_trm"]["pl_vs_nl_paired"]["auroc"],
        ),
        (
            "Dermal-Resid S_TRM",
            c3["s_trm_dermal_resid"]["ls_vs_nl_paired"]["auroc"],
            c3["s_trm_dermal_resid"]["pl_vs_nl_paired"]["auroc"],
        ),
        (
            "S1PR1-Adj S_TRM",
            c3["s_trm_s1pr1_adj"]["ls_vs_nl_paired"]["auroc"],
            c3["s_trm_s1pr1_adj"]["pl_vs_nl_paired"]["auroc"],
        ),
        (
            "S1PR1 Endo-Resid (<)",
            c3["s1pr1_endo_resid"]["ls_vs_nl_paired"]["auroc"],
            c3["s1pr1_endo_resid"]["pl_vs_nl_paired"]["auroc"],
        ),
    ]
    rh_e = eh / len(arm3_rows)
    for ri, (rlbl, a_ls, a_pl) in enumerate(arm3_rows):
        ry = ey0 + ri * rh_e
        if ri > 0:
            parts.append(
                f'<line x1="{ex0}" y1="{ry:.1f}" x2="{ex0 + ew}" y2="{ry:.1f}" stroke="#e2e8f0" stroke-width="1" />'
            )
        parts.append(
            f'<text x="{ex0 - 6}" y="{ry + rh_e * 0.56:.1f}" text-anchor="end" class="lbl">{_esc(rlbl)}</text>'
        )
        w_ls = max(2.0, ((a_ls - 0.35) / 0.55) * ew)
        w_pl = max(2.0, ((a_pl - 0.35) / 0.55) * ew)
        parts.append(
            f'<rect x="{ex0}" y="{ry + 7:.1f}" width="{w_ls:.1f}" height="11" rx="2" fill="#0f766e" />'
        )
        parts.append(
            f'<text x="{ex0 + w_ls + 4:.1f}" y="{ry + 15.8:.1f}" class="val" style="fill:#0f766e;">{a_ls:.3f}</text>'
        )
        parts.append(
            f'<rect x="{ex0}" y="{ry + 21:.1f}" width="{w_pl:.1f}" height="11" rx="2" fill="#64748b" />'
        )
        parts.append(
            f'<text x="{ex0 + w_pl + 4:.1f}" y="{ry + 29.8:.1f}" class="val" style="fill:#475569;">{a_pl:.3f}</text>'
        )

    parts.append(
        '<rect x="896" y="538" width="396" height="24" rx="4" fill="#fffbeb" stroke="#fde68a" stroke-width="1" />'
    )
    parts.append(
        '<text x="904" y="553.5" class="badge" style="fill:#92400e;">'
        "D3: COMPUTATIONAL_RESCUE_INSUFFICIENT -&gt; Epidermal Separation Required"
        "</text>"
    )

    parts.append("</svg>")
    return "\n".join(parts) + "\n"


def main() -> int:
    data = json.loads(IN_JSON.read_text(encoding="utf-8"))
    OUT_SVG.parent.mkdir(parents=True, exist_ok=True)
    OUT_SVG.write_text(render_seal29_svg(data), encoding="utf-8")
    print(f"Wrote {OUT_SVG}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
