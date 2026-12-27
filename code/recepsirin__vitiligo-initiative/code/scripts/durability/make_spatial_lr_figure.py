#!/usr/bin/env python3
"""Render Figure 14: 4-panel vector SVG for Seal #30 spatial L-R & JAK1-escape niche audit."""

from __future__ import annotations

import json
import math
from html import escape
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
DATA_JSON = ROOT / "docs" / "durability" / "data" / "spatial-lr-niche-validation.json"
OUT_SVG = ROOT / "docs" / "figures" / "methods" / "fig14_spatial_lr_niche_interactome.svg"

W, H = 1440, 960

MODULE_COLORS: dict[str, str] = {
    "A_Chemokine": "#dc2626",
    "B_Cytokine_Escape": "#ea580c",
    "C_Checkpoint": "#7c3aed",
    "D_Trophic_Niche": "#059669",
    "E_Adhesion": "#0d9488",
    "Vascular_Ctrl": "#475569",
}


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
        f'font-weight="{weight}" fill="{fill}" style="fill:{fill};" text-anchor="{anchor}">{escape(text)}</text>'
    )


def _stars(p: float) -> str:
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return ""


def build_svg(data: dict[str, Any]) -> str:
    s1 = data["arm1_scrna_lr"]
    s2 = data["arm2_visium_spatial"]
    s3 = data["arm3_olink_protein"]
    s4 = data["arm4_perturbation"]
    s5 = data["arm5_clinical_whitespace"]
    summ = data["summary"]

    parts: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',
        f'<rect width="{W}" height="{H}" fill="#f8fafc"/>',
        # Crisp publication white header matching Figures 1-13
        f'<rect x="0" y="0" width="{W}" height="74" fill="#ffffff"/>',
        f'<line x1="0" y1="74" x2="{W}" y2="74" stroke="#cbd5e1" stroke-width="1.5"/>',
        _t(
            28,
            32,
            "Seal #30 (Apache-2.0): Spatially-Constrained Cell-Cell Communication & JAK1-Escape Niche Interactome",
            size=19,
            weight="700",
            fill="#0f172a",
        ),
        _t(
            28,
            55,
            (
                f"PREREG-SPATIAL-LR-JAK1-ESCAPE-NICHE-2026-V1 (SHA-256 {data['seal']['sha256_prefix']}...)  |  "
                f"32 L-R Circuits x 7 Human Cohorts  |  Primary Gates: {summ['gates_passed']}/{summ['gates_total']} PASS (N5-N7) + 4 Honest Diagnostics  |  "
                f"{summ['n_white_space_zero_trial_axes']} Zero-Trial White-Space Circuits"
            ),
            size=11.5,
            weight="500",
            fill="#475569",
        ),
    ]

    # Four panel cards
    panels = [
        (20, 90, 690, 412),
        (730, 90, 690, 412),
        (20, 520, 690, 420),
        (730, 520, 690, 420),
    ]
    for px, py, pw, ph in panels:
        parts.append(
            f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="10" '
            f'fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>'
        )

    # =========================================================================
    # PANEL A: 8 um Visium HD Spatial Physical Adjacency vs Epidermal Depth
    # =========================================================================
    ax, ay, aw, ah = 84, 152, 594, 286
    parts.append(
        _t(
            38,
            116,
            "A. Intact 8 µm Visium HD Spatial Adjacency vs. Epidermal Depth (GSE326094)",
            size=14,
            weight="700",
            fill="#0f172a",
        )
    )
    parts.append(
        _t(
            38,
            134,
            "Zone-stratified ≤24 µm neighbor OR vs. depth; 3/3 adhesion PASS, KDR 72.2 µm & DLL4 93.1 µm (p=2.7e-39)",
            size=9.7,
            fill="#475569",
        )
    )

    x_min, x_max = -3.0, 102.0
    y_min, y_max = -0.8, 7.7  # log2(OR): -0.8 to 7.7 (OR 0.57 to 208)

    def xa(v: float) -> float:
        return ax + (v - x_min) / (x_max - x_min) * aw

    def ya(v: float) -> float:
        return ay + ah - (v - y_min) / (y_max - y_min) * ah

    # Epidermal zone shading (0 - 40 um) & dermal zone shading (> 80 um)
    parts.append(
        f'<rect x="{xa(0):.1f}" y="{ay}" width="{xa(40) - xa(0):.1f}" height="{ah}" fill="#ecfdf5" opacity="0.65"/>'
    )
    parts.append(
        f'<rect x="{xa(80):.1f}" y="{ay}" width="{xa(x_max) - xa(80):.1f}" height="{ah}" fill="#f1f5f9" opacity="0.85"/>'
    )
    parts.append(
        _t(
            xa(20),
            ay + 14,
            "Epidermal / DEJ (<40 µm)",
            size=9.5,
            weight="600",
            fill="#047857",
            anchor="middle",
        )
    )
    parts.append(
        _t(xa(91), ay + 14, "Deep Dermis", size=9.5, weight="600", fill="#475569", anchor="middle")
    )

    # Grid & axes
    for xv in (0, 20, 40, 60, 80, 100):
        px = xa(xv)
        parts.append(
            f'<line x1="{px:.1f}" y1="{ay}" x2="{px:.1f}" y2="{ay + ah}" stroke="#e2e8f0" stroke-width="1"/>'
        )
        parts.append(_t(px, ay + ah + 16, f"{xv}", size=10, fill="#475569", anchor="middle"))
    for yv, ylab in (
        (0.0, "1\u00d7"),
        (1.0, "2\u00d7"),
        (2.0, "4\u00d7"),
        (3.0, "8\u00d7"),
        (4.0, "16\u00d7"),
        (5.0, "32\u00d7"),
        (6.0, "64\u00d7"),
        (7.0, "128\u00d7"),
    ):
        py = ya(yv)
        parts.append(
            f'<line x1="{ax}" y1="{py:.1f}" x2="{ax + aw}" y2="{py:.1f}" stroke="#e2e8f0" stroke-width="1"/>'
        )
        parts.append(_t(ax - 8, py + 4, ylab, size=9.8, fill="#475569", anchor="end"))

    # Threshold lines
    parts.append(
        f'<line x1="{ax}" y1="{ya(math.log2(1.25)):.1f}" x2="{ax + aw}" y2="{ya(math.log2(1.25)):.1f}" '
        'stroke="#0d9488" stroke-width="1.2" stroke-dasharray="4,3"/>'
    )
    parts.append(
        _t(
            ax + aw - 4,
            ya(math.log2(1.25)) - 4,
            "OR = 1.25 gate",
            size=9,
            fill="#0d9488",
            anchor="end",
        )
    )
    parts.append(
        f'<line x1="{xa(80):.1f}" y1="{ay}" x2="{xa(80):.1f}" y2="{ay + ah}" '
        'stroke="#64748b" stroke-width="1.2" stroke-dasharray="4,3"/>'
    )
    parts.append(
        f'<rect x="{ax}" y="{ay}" width="{aw}" height="{ah}" fill="none" stroke="#94a3b8" stroke-width="1"/>'
    )
    parts.append(
        _t(
            ax + aw / 2,
            ay + ah + 34,
            "Median Distance from Intact Epidermis (µm, Seal #16 32 µm Partition)",
            size=10.5,
            weight="600",
            fill="#334155",
            anchor="middle",
        )
    )
    parts.append(
        f'<text x="40" y="{ay + ah / 2:.1f}" font-family="system-ui, -apple-system, Helvetica, Arial, sans-serif" '
        f'font-size="10.5" font-weight="600" fill="#334155" text-anchor="middle" '
        f'transform="rotate(-90 40 {ay + ah / 2:.1f})">Neighbor ≤24 µm Enrichment (OR, log2 scale)</text>'
    )

    # Plot observable pairs
    callout_offsets: dict[str, tuple[float, float, str]] = {
        "CXCL9->CXCR3": (14, 4, "start"),
        "CXCL12->CXCR4": (10, -10, "start"),
        "CCL5->CCR5": (-10, 12, "end"),
        "LGALS9->HAVCR2": (12, 4, "start"),
        "NECTIN2->TIGIT": (12, -10, "start"),
        "EDN3->EDNRB": (12, -4, "start"),
        "MIF->CD74": (-12, -10, "end"),
        "CDH1->CDH1": (12, -10, "start"),
        "LAMA3->ITGB4": (12, 6, "start"),
        "CSF1->CSF1R": (10, -14, "start"),
        "IL7->IL7R": (10, 14, "start"),
        "KITLG->KIT": (10, 14, "start"),
        "VEGFA->KDR": (-10, -14, "end"),
        "DLL4->NOTCH1": (-8, 16, "end"),
    }

    for pid, r2 in s2["per_pair"].items():
        if not r2["observable"]:
            continue
        or_v = r2["zone_neighbor_24um_or"]
        if or_v is None or or_v <= 0.0:
            continue
        # For DLL4->NOTCH1 use DLL4 ligand depth (93.12 um) as vascular anchor, else receptor depth
        dep = (
            r2["ligand_median_depth_um"]
            if pid == "DLL4->NOTCH1"
            else r2["receptor_median_depth_um"]
        )
        if dep is None:
            continue
        yv = max(y_min + 0.1, min(y_max - 0.1, math.log2(or_v)))
        mod = r2["module"]
        if pid in ("VEGFA->KDR", "DLL4->NOTCH1"):
            col = MODULE_COLORS["Vascular_Ctrl"]
        elif mod == "E_Adhesion_Vascular":
            col = MODULE_COLORS["E_Adhesion"]
        else:
            col = MODULE_COLORS[mod]
        cx, cy = xa(dep), ya(yv)
        radius = 5.6 if pid in callout_offsets else 4.0
        parts.append(
            f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{radius}" fill="{col}" stroke="#ffffff" stroke-width="1.2" opacity="0.92"/>'
        )
        if pid in callout_offsets:
            dx, dy, anch = callout_offsets[pid]
            lx, ly = cx + dx, cy + dy
            parts.append(
                f'<line x1="{cx:.1f}" y1="{cy:.1f}" x2="{lx - (3 if anch == "start" else -3):.1f}" y2="{ly - 3:.1f}" '
                'stroke="#94a3b8" stroke-width="0.8"/>'
            )
            short_lbl = f"{pid} ({or_v:.1f}\u00d7)" if or_v >= 10 else pid
            if pid == "VEGFA->KDR":
                short_lbl = "VEGFA->KDR (72µm)"
            elif pid == "DLL4->NOTCH1":
                short_lbl = "DLL4->NOTCH1 (93µm)"
            parts.append(_t(lx, ly, short_lbl, size=9.2, weight="600", fill="#1e293b", anchor=anch))

    # Legend for Panel A
    leg_items = [
        ("Chemokine", MODULE_COLORS["A_Chemokine"]),
        ("Cytokine/Escape", MODULE_COLORS["B_Cytokine_Escape"]),
        ("Checkpoint", MODULE_COLORS["C_Checkpoint"]),
        ("Trophic", MODULE_COLORS["D_Trophic_Niche"]),
        ("Adhesion", MODULE_COLORS["E_Adhesion"]),
        ("Vascular Ctrl", MODULE_COLORS["Vascular_Ctrl"]),
    ]
    lx_cur = 42.0
    for lname, lcol in leg_items:
        parts.append(f'<circle cx="{lx_cur:.1f}" cy="489" r="4.2" fill="{lcol}"/>')
        parts.append(_t(lx_cur + 8, 492.5, lname, size=9.4, weight="500", fill="#334155"))
        lx_cur += len(lname) * 6.2 + 28

    # =========================================================================
    # PANEL B: Causal JAK1-Escape Quadrant (GSE234070 Human Skin Explants)
    # =========================================================================
    bx, by, bw, bh = 796, 152, 594, 286
    parts.append(
        _t(
            748,
            116,
            "B. Causal IFN-\u03b3 Induction vs. JAK1 si3033 Suppression (GSE234070, n=28)",
            size=14,
            weight="700",
            fill="#0f172a",
        )
    )
    parts.append(
        _t(
            748,
            134,
            "Gate N5 PASS: IFN core induced >=1.5 & 3/4 >10% reversed vs. innate/stromal persistence; single-timepoint caveat (Tang 2026)",
            size=10.3,
            fill="#475569",
        )
    )

    bx_min, bx_max = -1.0, 11.2
    by_min, by_max = -42.0, 56.0

    def xb(v: float) -> float:
        return bx + (v - bx_min) / (bx_max - bx_min) * bw

    def yb(v: float) -> float:
        return by + bh - (v - by_min) / (by_max - by_min) * bh

    # Shaded quadrants: top-right = JAK1 sensitive (>10% rev, IFNg > 0.5); bottom-right = single-timepoint escape (<10%)
    parts.append(
        f'<rect x="{xb(0.5):.1f}" y="{by}" width="{xb(bx_max) - xb(0.5):.1f}" height="{yb(10.0) - by:.1f}" fill="#eff6ff" opacity="0.75"/>'
    )
    parts.append(
        f'<rect x="{xb(0.5):.1f}" y="{yb(10.0):.1f}" width="{xb(bx_max) - xb(0.5):.1f}" height="{by + bh - yb(10.0):.1f}" fill="#fef2f2" opacity="0.75"/>'
    )
    parts.append(
        _t(
            xb(5.8),
            by + 15,
            "JAK1-Sensitive (>10% Reversal)",
            size=9.6,
            weight="600",
            fill="#1d4ed8",
            anchor="middle",
        )
    )
    parts.append(
        _t(
            xb(5.8),
            by + bh - 8,
            "Single-Timepoint JAK1-Escape (<10% Suppression)",
            size=9.6,
            weight="600",
            fill="#b91c1c",
            anchor="middle",
        )
    )

    for xv in (0, 2, 4, 6, 8, 10):
        px = xb(xv)
        parts.append(
            f'<line x1="{px:.1f}" y1="{by}" x2="{px:.1f}" y2="{by + bh}" stroke="#e2e8f0" stroke-width="1"/>'
        )
        parts.append(
            _t(
                px,
                by + bh + 16,
                f"+{xv}" if xv > 0 else "0",
                size=10,
                fill="#475569",
                anchor="middle",
            )
        )
    for yv in (-40, -20, 0, 10, 20, 40, 50):
        py = yb(yv)
        parts.append(
            f'<line x1="{bx}" y1="{py:.1f}" x2="{bx + bw}" y2="{py:.1f}" stroke="#e2e8f0" stroke-width="1"/>'
        )
        parts.append(
            _t(
                bx - 8,
                py + 4,
                f"{yv:+d}%" if yv != 0 else "0%",
                size=9.8,
                fill="#475569",
                anchor="end",
            )
        )

    parts.append(
        f'<line x1="{bx}" y1="{yb(10.0):.1f}" x2="{bx + bw}" y2="{yb(10.0):.1f}" stroke="#dc2626" stroke-width="1.3" stroke-dasharray="5,3"/>'
    )
    parts.append(
        f'<line x1="{xb(0.5):.1f}" y1="{by}" x2="{xb(0.5):.1f}" y2="{by + bh}" stroke="#64748b" stroke-width="1.1" stroke-dasharray="4,3"/>'
    )
    parts.append(
        f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" fill="none" stroke="#94a3b8" stroke-width="1"/>'
    )
    parts.append(
        _t(
            bx + bw / 2,
            by + bh + 34,
            "IFN-\u03b3 Induction in Human Skin Explants (log2FC, siNTC Stim vs Unstim)",
            size=10.5,
            weight="600",
            fill="#334155",
            anchor="middle",
        )
    )
    parts.append(
        f'<text x="750" y="{by + bh / 2:.1f}" font-family="system-ui, -apple-system, Helvetica, Arial, sans-serif" '
        f'font-size="10.5" font-weight="600" fill="#334155" text-anchor="middle" '
        f'transform="rotate(-90 750 {by + bh / 2:.1f})">JAK1 si3033 Reversal / Suppression (%)</text>'
    )

    b_genes_layout: dict[str, tuple[float, float, str, str]] = {
        "CXCL16": (10, 4, "start", "#2563eb"),
        "CD274": (10, -14, "start", "#7c3aed"),
        "CXCL11": (-10, -12, "end", "#2563eb"),
        "CXCL10": (-6, 18, "end", "#2563eb"),
        "CXCL9": (-10, 12, "end", "#dc2626"),
        "LGALS9": (10, 18, "start", "#7c3aed"),
        "IL1B": (-4, -24, "middle", "#2563eb"),
        "IL15": (-14, -18, "end", "#2563eb"),
        "CCL5": (10, 4, "start", "#dc2626"),
        "IL7": (-12, -10, "end", "#ea580c"),
        "LAMC2": (10, 10, "start", "#0d9488"),
        "CSF1": (10, 4, "start", "#dc2626"),
        "WNT5A": (10, 4, "start", "#059669"),
        "MIF": (10, -8, "start", "#dc2626"),
        "KITLG": (10, 4, "start", "#059669"),
        "PDCD1LG2": (10, 6, "start", "#7c3aed"),
    }
    ex_map = s4["gse234070_per_gene"]
    for g, (dx, dy, anch, col) in b_genes_layout.items():
        row = ex_map[g]
        xv = float(row["ifng_log2fc"])
        yv_raw = (
            float(row["jak1_reversal_pct"])
            if row["jak1_reversal_pct"] is not None
            else float(row["linear_suppression_pct"])
        )
        yv = max(by_min + 2.0, min(by_max - 2.0, yv_raw))
        cx, cy = xb(xv), yb(yv)
        parts.append(
            f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="5.3" fill="{col}" stroke="#ffffff" stroke-width="1.2"/>'
        )
        lx, ly = cx + dx, cy + dy
        parts.append(
            f'<line x1="{cx:.1f}" y1="{cy:.1f}" x2="{lx - (2 if anch == "start" else -2):.1f}" y2="{ly - 3:.1f}" stroke="#94a3b8" stroke-width="0.8"/>'
        )
        parts.append(
            _t(lx, ly, f"{g} ({yv_raw:+.0f}%)", size=9.2, weight="600", fill="#1e293b", anchor=anch)
        )

    parts.append(
        _t(
            748,
            491,
            "Note: Dotted red line = +10% reversal gate; DKK1 (-269% linear) & CXCL12 (-79% linear) fall below y-axis floor (unreversed).",
            size=9.3,
            fill="#64748b",
        )
    )

    # =========================================================================
    # PANEL C: Cell-Autonomous Melanocyte Receptor Blindness (GSE129921, n=4)
    # =========================================================================
    cx0, cy0, cw, ch = 128, 586, 540, 290
    parts.append(
        _t(
            38,
            546,
            "C. Cell-Autonomous Melanocyte Receptor Blindness Under IFN-\u03b3 (GSE129921)",
            size=14,
            weight="700",
            fill="#0f172a",
        )
    )
    parts.append(
        _t(
            38,
            564,
            "Gate N6 PASS (n=4 paired human melanocyte donors, 0 T cells): IFN-\u03b3 strips 5 trophic/adhesion receptors while driving PD-L1 (+32\u00d7)",
            size=10.3,
            fill="#475569",
        )
    )

    mel_genes_order = [
        ("CD274 (PD-L1)", "CD274"),
        ("ITGA6", "ITGA6"),
        ("DDR1", "DDR1"),
        ("LRP6", "LRP6"),
        ("FZD1 (Wnt)", "FZD1"),
        ("EDNRB (Endoth.)", "EDNRB"),
        ("IL1R1", "IL1R1"),
        ("MET (HGF)", "MET"),
        ("KIT (SCF)", "KIT"),
        ("CDH1 (E-cadh.)", "CDH1"),
    ]
    c_min, c_max = -1.7, 6.4

    def xc(v: float) -> float:
        return cx0 + (v - c_min) / (c_max - c_min) * cw

    for xv in (-1.5, -1.0, -0.5, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0):
        px = xc(xv)
        stroke = "#475569" if abs(xv) < 1e-6 else "#e2e8f0"
        sw = "1.3" if abs(xv) < 1e-6 else "1"
        parts.append(
            f'<line x1="{px:.1f}" y1="{cy0}" x2="{px:.1f}" y2="{cy0 + ch}" stroke="{stroke}" stroke-width="{sw}"/>'
        )
        parts.append(
            _t(
                px,
                cy0 + ch + 16,
                f"{xv:+.1f}" if xv != 0 else "0",
                size=9.8,
                fill="#475569",
                anchor="middle",
            )
        )

    row_h = ch / len(mel_genes_order)
    mel_map = s4["gse129921_per_gene"]
    for idx, (label, g) in enumerate(mel_genes_order):
        r = mel_map[g]
        val = float(r["ifng_minus_pbs_log2fc"])
        dmso = float(r["dmso_minus_pbs_log2fc"] or 0.0)
        p_t = float(r["paired_t_p"])
        ymid = cy0 + (idx + 0.5) * row_h
        bar_h = row_h * 0.56
        x0 = xc(0.0)
        xv = xc(val)
        col = "#7c3aed" if g == "CD274" else ("#0d9488" if val >= 0 else "#dc2626")
        if abs(val) < 0.25:
            col = "#94a3b8"
        parts.append(
            f'<rect x="{min(x0, xv):.1f}" y="{ymid - bar_h / 2:.1f}" width="{max(abs(xv - x0), 1.5):.1f}" '
            f'height="{bar_h:.1f}" rx="2.5" fill="{col}" opacity="0.88"/>'
        )
        # DMSO solvent control diamond
        dx_pos = xc(dmso)
        parts.append(
            f'<polygon points="{dx_pos:.1f},{ymid - 4.2:.1f} {dx_pos + 4.2:.1f},{ymid:.1f} {dx_pos:.1f},{ymid + 4.2:.1f} {dx_pos - 4.2:.1f},{ymid:.1f}" '
            'fill="#ffffff" stroke="#334155" stroke-width="1.3"/>'
        )
        parts.append(
            _t(cx0 - 8, ymid + 3.8, label, size=10, weight="600", fill="#1e293b", anchor="end")
        )
        st = _stars(p_t)
        dir_txt = f"{val:+.2f}{st} ({r['n_donors_up'] if val >= 0 else r['n_donors_down']}/4)"
        if val >= 0:
            parts.append(
                _t(
                    max(xv, dx_pos) + 8,
                    ymid + 3.6,
                    dir_txt,
                    size=9.2,
                    weight="600",
                    fill="#1e293b",
                    anchor="start",
                )
            )
        else:
            parts.append(
                _t(
                    max(x0, dx_pos) + 9,
                    ymid + 3.6,
                    dir_txt,
                    size=9.2,
                    weight="600",
                    fill="#991b1b",
                    anchor="start",
                )
            )

    parts.append(
        f'<rect x="{cx0}" y="{cy0}" width="{cw}" height="{ch}" fill="none" stroke="#94a3b8" stroke-width="1"/>'
    )
    parts.append(
        _t(
            cx0 + cw / 2,
            cy0 + ch + 34,
            "Paired IFNg - PBS Expression Shift (log2FC)  |  ◇ = DMSO Solvent Control",
            size=10.2,
            weight="600",
            fill="#334155",
            anchor="middle",
        )
    )
    # Callout box inside empty lower-right area of Panel C
    parts.append(
        '<rect x="386" y="756" width="272" height="106" rx="7" fill="#fefce8" stroke="#eab308" stroke-width="1"/>'
    )
    parts.append(
        _t(
            398,
            775,
            "Cross-Modal Receptor Blindness Paradox",
            size=10.3,
            weight="700",
            fill="#854d0e",
        )
    )
    parts.append(
        _t(398, 793, "• Blister Olink SCF (KITLG): +1.37 (p=0.0012)", size=9.5, fill="#713f12")
    )
    parts.append(
        _t(398, 809, "• Blister Olink HGF ligand: +0.94 (p=0.0002)", size=9.5, fill="#713f12")
    )
    parts.append(
        _t(
            398,
            825,
            "• Yet IFN-\u03b3 strips KIT, MET, EDNRB, FZD1, CDH1",
            size=9.5,
            weight="600",
            fill="#991b1b",
        )
    )
    parts.append(
        _t(398, 841, "  in 4/4 melanocyte donors (0 T cells present),", size=9.5, fill="#713f12")
    )
    parts.append(
        _t(398, 855, "  matching GSE311770 clinical lesion depletion.", size=9.5, fill="#713f12")
    )

    # =========================================================================
    # PANEL D: 7-Modality Evidence Matrix & Clinical Trial White-Space (N7)
    # =========================================================================
    parts.append(
        _t(
            748,
            546,
            "D. Multi-Modal Evidence & Clinical Trial White-Space Map (Gate N7 PASS)",
            size=14,
            weight="700",
            fill="#0f172a",
        )
    )
    parts.append(
        _t(
            748,
            564,
            "11 supported zero-trial circuits (6 JAK1-escape + 5 melanocyte trophic/adhesion deficit) vs. validated JAK1/IL-15 clinical core",
            size=10.3,
            fill="#475569",
        )
    )

    priority_rows = [
        # 6 JAK1-Escape White-Space
        ("CXCL9->CXCR3", "JAK1-Escape"),
        ("CCL5->CCR5", "JAK1-Escape"),
        ("CXCL12->CXCR4", "JAK1-Escape"),
        ("MIF->CD74", "JAK1-Escape"),
        ("CSF1->CSF1R", "JAK1-Escape"),
        ("IFNG->IFNGR1", "JAK1-Escape"),
        # 5 Trophic / Adhesion Deficit White-Space
        ("KITLG->KIT", "Trophic Loss"),
        ("EDN1->EDNRB", "Trophic Loss"),
        ("EDN3->EDNRB", "Trophic Loss"),
        ("WNT5A->FZD1", "Trophic Loss"),
        ("CDH1->CDH1", "Trophic Loss"),
        # 3 Reference / Validated Core
        ("IL15->IL2RB", "Clinical Core"),
        ("IL7->IL7R", "JAK1-Sens.*"),
        ("LAMC2->ITGA6", "Remodeling"),
    ]

    cols_x = [954, 1024, 1098, 1174, 1252, 1348]
    col_hdrs = [
        "scRNA\n(GSE298871)",
        "Spatial 8µm\n(≤24µm OR)",
        "Olink\n(GSE182301)",
        "Explant\n(si3033)",
        "Melanocyte\n(IFNg Rec.)",
        "Vitiligo\nTrials",
    ]
    for cx_col, hdr in zip(cols_x, col_hdrs, strict=True):
        l1, l2 = hdr.split("\n")
        parts.append(_t(cx_col, 588, l1, size=9.0, weight="700", fill="#334155", anchor="middle"))
        parts.append(_t(cx_col, 600, l2, size=8.4, weight="500", fill="#64748b", anchor="middle"))
    parts.append('<line x1="744" y1="607" x2="1402" y2="607" stroke="#94a3b8" stroke-width="1"/>')

    y_start = 624.0
    dy_row = 22.0
    for i, (pid, tag) in enumerate(priority_rows):
        ry = y_start + i * dy_row
        if i in (6, 11):
            parts.append(
                f'<line x1="744" y1="{ry - 13:.1f}" x2="1402" y2="{ry - 13:.1f}" stroke="#cbd5e1" stroke-width="1" stroke-dasharray="3,2"/>'
            )
        if i % 2 == 1:
            parts.append(
                f'<rect x="744" y="{ry - 12:.1f}" width="658" height="{dy_row:.1f}" fill="#f8fafc"/>'
            )

        r1 = s1["per_pair"][pid]
        r2 = s2["per_pair"][pid]
        lig, rec = pid.split("->")
        r4l = s4["gse234070_per_gene"][lig]
        r4m = s4["gse129921_per_gene"][rec]
        r5 = s5["per_pair"][pid]
        ol = s3["per_protein"].get(lig)

        tag_col = (
            "#b91c1c"
            if tag == "JAK1-Escape"
            else ("#047857" if tag == "Trophic Loss" else "#1d4ed8")
        )
        parts.append(_t(746, ry + 3, pid, size=9.3, weight="700", fill="#0f172a"))
        parts.append(_t(842, ry + 3, tag, size=8.2, weight="600", fill=tag_col))

        # Col 1: scRNA dominant WS intensity
        ws_v = float(r1["dominant_ws_mean"])
        c1_bg = "#dcfce7" if ws_v >= 1.5 else ("#fef9c3" if ws_v >= 0.5 else "#f1f5f9")
        parts.append(
            f'<rect x="{cols_x[0] - 25}" y="{ry - 9:.1f}" width="50" height="17" rx="3" fill="{c1_bg}"/>'
        )
        parts.append(
            _t(
                cols_x[0],
                ry + 3,
                f"{ws_v:.2f}",
                size=8.8,
                weight="600",
                fill="#1e293b",
                anchor="middle",
            )
        )

        # Col 2: Spatial OR
        if r2["observable"] and r2["zone_neighbor_24um_or"] is not None:
            ov = float(r2["zone_neighbor_24um_or"])
            c2_bg = "#fee2e2" if ov >= 5.0 else ("#dcfce7" if ov >= 1.25 else "#f1f5f9")
            txt2 = f"{ov:.1f}\u00d7" if ov >= 10 else f"{ov:.2f}\u00d7"
        else:
            c2_bg = "#f1f5f9"
            txt2 = "sparse"
        parts.append(
            f'<rect x="{cols_x[1] - 28}" y="{ry - 9:.1f}" width="56" height="17" rx="3" fill="{c2_bg}"/>'
        )
        parts.append(
            _t(cols_x[1], ry + 3, txt2, size=8.6, weight="600", fill="#1e293b", anchor="middle")
        )

        # Col 3: Olink protein
        if ol is not None and ol["median_log2_l_minus_nl"] is not None:
            dv = float(ol["median_log2_l_minus_nl"])
            c3_bg = "#dcfce7" if float(ol["wilcoxon_p_greater"]) < 0.05 else "#fef9c3"
            txt3 = f"{dv:+.2f}{_stars(float(ol['wilcoxon_p_greater']))}"
        else:
            c3_bg = "#f8fafc"
            txt3 = "—"
        parts.append(
            f'<rect x="{cols_x[2] - 29}" y="{ry - 9:.1f}" width="58" height="17" rx="3" fill="{c3_bg}"/>'
        )
        parts.append(
            _t(cols_x[2], ry + 3, txt3, size=8.6, weight="600", fill="#334155", anchor="middle")
        )

        # Col 4: Explant si3033 reversal
        rev_v = r4l["jak1_reversal_pct"]
        if rev_v is not None:
            rv = float(rev_v)
            c4_bg = "#dbeafe" if rv > 10.0 else "#fee2e2"
            txt4 = f"{rv:+.0f}%"
        else:
            lv = float(r4l["linear_suppression_pct"])
            c4_bg = "#dbeafe" if lv > 10.0 else "#fef2f2"
            txt4 = f"{lv:+.0f}% lin"
        parts.append(
            f'<rect x="{cols_x[3] - 30}" y="{ry - 9:.1f}" width="60" height="17" rx="3" fill="{c4_bg}"/>'
        )
        parts.append(
            _t(cols_x[3], ry + 3, txt4, size=8.5, weight="600", fill="#1e293b", anchor="middle")
        )

        # Col 5: Melanocyte receptor log2FC
        mv = float(r4m["ifng_minus_pbs_log2fc"])
        mp = float(r4m["paired_t_p"])
        c5_bg = (
            "#fee2e2"
            if (mv <= -0.5 and mp < 0.05)
            else ("#ede9fe" if (mv >= 1.0 and mp < 0.05) else "#f8fafc")
        )
        txt5 = f"{mv:+.2f}{_stars(mp)}" if abs(mv) >= 0.05 else "0.00"
        parts.append(
            f'<rect x="{cols_x[4] - 30}" y="{ry - 9:.1f}" width="60" height="17" rx="3" fill="{c5_bg}"/>'
        )
        parts.append(
            _t(cols_x[4], ry + 3, txt5, size=8.5, weight="600", fill="#1e293b", anchor="middle")
        )

        # Col 6: Vitiligo Trials
        nt = int(r5["curated_vitiligo_trials"])
        if nt == 0:
            parts.append(
                f'<rect x="{cols_x[5] - 32}" y="{ry - 9:.1f}" width="64" height="17" rx="8" fill="#dc2626"/>'
            )
            parts.append(
                _t(
                    cols_x[5],
                    ry + 3,
                    "0 trials",
                    size=8.6,
                    weight="700",
                    fill="#ffffff",
                    anchor="middle",
                )
            )
        else:
            parts.append(
                f'<rect x="{cols_x[5] - 32}" y="{ry - 9:.1f}" width="64" height="17" rx="8" fill="#1d4ed8"/>'
            )
            parts.append(
                _t(
                    cols_x[5],
                    ry + 3,
                    f"{nt} trials",
                    size=8.6,
                    weight="700",
                    fill="#ffffff",
                    anchor="middle",
                )
            )

    parts.append(
        _t(
            748,
            932,
            "*IL7 ligand (+7% rev) escapes single-timepoint JAK1 si3033 while IL7R receptor partially declines (-28%). All 11 white-space axes = 0 trials in vitiligo.db.",
            size=8.8,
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
    print(f"Wrote Figure 14 SVG: {OUT_SVG} ({len(svg_text):,} bytes)")


if __name__ == "__main__":
    main()
