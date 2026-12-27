#!/usr/bin/env python3
"""Render Figure 15: 4-panel vector SVG for Seal #31 human genetics & druggability safety audit."""

from __future__ import annotations

import json
from html import escape
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
DATA_JSON = ROOT / "docs" / "durability" / "data" / "human-genetics-druggability-validation.json"
OUT_SVG = ROOT / "docs" / "figures" / "methods" / "fig15_human_genetics_druggability_safety.svg"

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
    g1a = data["arm1_human_genetics"]["gate_g1a_mendelian_pigmentation"]
    g1b = data["arm1_human_genetics"]["gate_g1b_autoimmune_gwas"]
    g4 = data["arm4_ctgov_human_safety"]["gate_g4"]
    per_gene = data["per_gene"]

    parts: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',
        f'<rect width="{W}" height="{H}" fill="#f8fafc"/>',
        # Crisp white publication header matching Figures 1-14
        f'<rect x="0" y="0" width="{W}" height="74" fill="#ffffff"/>',
        f'<line x1="0" y1="74" x2="{W}" y2="74" stroke="#cbd5e1" stroke-width="1.5"/>',
        _t(
            28,
            32,
            "Seal #31 (Apache-2.0): Human Genetics, gnomAD Constraint, Zero-Onc Repurposing & ClinicalTrials.gov Safety",
            size=18.5,
            weight="700",
            fill="#0f172a",
        ),
        _t(
            28,
            55,
            (
                f"PREREG-HUMAN-GENETICS-DRUGGABILITY-SAFETY-NICHE-2026-V1 (SHA-256 {data['seal']['sha256_prefix']}...)  |  "
                f"78 Niche & Matrix Genes (Open Targets 26.09 + CT.gov v2)  |  "
                f"Gates: {summ['gates_passed']}/{summ['gates_total']} PASS (G1a, G1b, G3-G5; G2 p=0.015)  |  "
                f"{summ['n_zero_onc_escape_drugs']} Zero-Onc Drugs / {summ['n_blocked_wrong_direction_antagonists']} Wrong-Dir Blocked"
            ),
            size=11.0,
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
    # PANEL A: Human Causal Genetics Double Dissociation (G1a & G1b PASS)
    # =========================================================================
    parts.append(
        _t(
            38,
            116,
            "A. Human Causal Genetics Double Dissociation (Open Targets 26.09, n=78)",
            size=13.8,
            weight="700",
            fill="#0f172a",
        )
    )
    parts.append(
        _t(
            38,
            134,
            "G1a PASS: Mendelian hypopigmentation enriches Class 1 (p=5.3e-3); G1b PASS: autoimmune GWAS enriches Immune (p=0.010)",
            size=9.8,
            fill="#475569",
        )
    )

    ax, ay, aw, ah = 84, 162, 594, 184
    for yv in (0, 20, 40, 60):
        py = ay + ah - (yv / 65.0) * ah
        parts.append(
            f'<line x1="{ax}" y1="{py:.1f}" x2="{ax + aw}" y2="{py:.1f}" stroke="#e2e8f0" stroke-width="1"/>'
        )
        parts.append(_t(ax - 8, py + 4, f"{yv}%", size=9.8, fill="#475569", anchor="end"))
    parts.append(
        f'<rect x="{ax}" y="{ay}" width="{aw}" height="{ah}" fill="none" stroke="#94a3b8" stroke-width="1"/>'
    )

    # Group 1: Mendelian Pigmentation (left half) | Group 2: Autoimmune GWAS (right half)
    c1_mend_pct = 100.0 * len(g1a["class1_hits"]) / g1a["class1_n"]
    c2_mend_pct = 100.0 * len(g1a["class2_hits"]) / g1a["class2_n"]
    imm_gwas_pct = 100.0 * len(g1b["immune_hits"]) / g1b["immune_classes_n"]
    c1_gwas_pct = 100.0 * len(g1b["class1_hits"]) / g1b["class1_n"]

    bar_specs = [
        (
            ax + 78,
            c1_mend_pct,
            "#059669",
            f"{c1_mend_pct:.1f}%",
            f"{len(g1a['class1_hits'])}/{g1a['class1_n']}",
            "Class 1\nTrophic/Pigment",
        ),
        (
            ax + 174,
            c2_mend_pct,
            "#94a3b8",
            f"{c2_mend_pct:.1f}%",
            f"{len(g1a['class2_hits'])}/{g1a['class2_n']}",
            "Class 2\nImmune/Escape",
        ),
        (
            ax + 372,
            imm_gwas_pct,
            "#2563eb",
            f"{imm_gwas_pct:.1f}%",
            f"{len(g1b['immune_hits'])}/{g1b['immune_classes_n']}",
            "Classes 2+3\nImmune/Checkpt",
        ),
        (
            ax + 468,
            c1_gwas_pct,
            "#94a3b8",
            f"{c1_gwas_pct:.1f}%",
            f"{len(g1b['class1_hits'])}/{g1b['class1_n']}",
            "Class 1\nTrophic/Pigment",
        ),
    ]
    bw = 66.0
    for bx_c, pct, col, lbl_pct, lbl_cnt, xlab in bar_specs:
        bh_px = (pct / 65.0) * ah
        by_top = ay + ah - bh_px
        parts.append(
            f'<rect x="{bx_c - bw / 2:.1f}" y="{by_top:.1f}" width="{bw:.1f}" height="{max(bh_px, 2.0):.1f}" '
            f'rx="4" fill="{col}" opacity="0.9"/>'
        )
        parts.append(
            _t(
                bx_c,
                by_top - 6,
                f"{lbl_pct} ({lbl_cnt})",
                size=9.6,
                weight="700",
                fill="#0f172a",
                anchor="middle",
            )
        )
        xl1, xl2 = xlab.split("\n")
        parts.append(
            _t(bx_c, ay + ah + 15, xl1, size=9.3, weight="600", fill="#334155", anchor="middle")
        )
        parts.append(_t(bx_c, ay + ah + 27, xl2, size=8.8, fill="#64748b", anchor="middle"))

    # Significance brackets
    parts.append(
        f'<line x1="{ax + 78}" y1="{ay + 22}" x2="{ax + 174}" y2="{ay + 22}" stroke="#047857" stroke-width="1.2"/>'
    )
    parts.append(
        _t(
            ax + 126,
            ay + 16,
            "G1a PASS \u00b7 Fisher p = 0.0053",
            size=9.4,
            weight="700",
            fill="#047857",
            anchor="middle",
        )
    )
    parts.append(
        f'<line x1="{ax + 372}" y1="{ay + 22}" x2="{ax + 468}" y2="{ay + 22}" stroke="#1d4ed8" stroke-width="1.2"/>'
    )
    parts.append(
        _t(
            ax + 420,
            ay + 16,
            "G1b PASS \u00b7 Fisher p = 0.0102",
            size=9.4,
            weight="700",
            fill="#1d4ed8",
            anchor="middle",
        )
    )
    parts.append(
        f'<line x1="{ax + 273}" y1="{ay + 8}" x2="{ax + 273}" y2="{ay + ah - 4}" stroke="#cbd5e1" stroke-width="1" stroke-dasharray="4,3"/>'
    )

    # Informative gene-list callout boxes beneath bars
    parts.append(
        '<rect x="38" y="390" width="318" height="96" rx="7" fill="#ecfdf5" stroke="#a7f3d0" stroke-width="1"/>'
    )
    parts.append(
        _t(
            50,
            409,
            "Mendelian Human Depigmentation (7 Class 1 + NLRP1)",
            size=9.8,
            weight="700",
            fill="#065f46",
        )
    )
    parts.append(
        _t(
            50,
            427,
            "\u2022 Seal #30 receptor-blindness genes (4): KIT (piebaldism),",
            size=9.1,
            fill="#064e3b",
        )
    )
    parts.append(
        _t(50, 443, "  KITLG, EDNRB & EDN3 (Waardenburg syndrome type 4)", size=9.1, fill="#064e3b")
    )
    parts.append(
        _t(
            50,
            459,
            "\u2022 Core melanogenic regulators (3): MITF, TYR, DCT",
            size=9.1,
            fill="#064e3b",
        )
    )
    parts.append(
        _t(
            50,
            475,
            "\u2022 Sole Class 2 Mendelian hit: NLRP1 (vitiligo MONDO_0008661)",
            size=9.1,
            weight="600",
            fill="#047857",
        )
    )

    parts.append(
        '<rect x="372" y="390" width="320" height="96" rx="7" fill="#eff6ff" stroke="#bfdbfe" stroke-width="1"/>'
    )
    parts.append(
        _t(
            384,
            409,
            "Human Autoimmune GWAS Anchors (22/45 Immune)",
            size=9.8,
            weight="700",
            fill="#1e3a8a",
        )
    )
    parts.append(
        _t(
            384,
            427,
            "\u2022 Vitiligo & multi-autoimmune loci: IL2RA, IL21R, GZMB,",
            size=9.1,
            fill="#1e40af",
        )
    )
    parts.append(
        _t(384, 443, "  CTLA4, IL7R, CCR5, IFNG, IFNGR1, TNFRSF1A, IL1RN", size=9.1, fill="#1e40af")
    )
    parts.append(
        _t(
            384,
            459,
            "\u2022 Core JAK/STAT anchors: TYK2, JAK2, JAK1, STAT1 (Class 4)",
            size=9.1,
            fill="#1e40af",
        )
    )
    parts.append(
        _t(
            384,
            475,
            "\u2022 Confirms immune white-space vs. melanocyte genetic split",
            size=9.1,
            fill="#1d4ed8",
        )
    )

    # =========================================================================
    # PANEL B: gnomAD Genetic Constraint (LOEUF) Stratification (G2 Near-Miss)
    # =========================================================================
    parts.append(
        _t(
            748,
            116,
            "B. Human gnomAD Loss-of-Function Constraint (LOEUF) by Functional Class",
            size=13.8,
            weight="700",
            fill="#0f172a",
        )
    )
    parts.append(
        _t(
            748,
            134,
            "G2 honest near-miss (Class 1 med 0.607 vs Class 2 0.892, MW p=0.0150 vs <0.01); 19 LOF-tolerant Class 2 targets",
            size=9.8,
            fill="#475569",
        )
    )

    bx, by, bw_p, bh_p = 876, 158, 520, 276
    x_lo, x_hi = 0.0, 2.35

    def xb(v: float) -> float:
        return bx + (min(max(v, x_lo), x_hi) - x_lo) / (x_hi - x_lo) * bw_p

    # Shaded topical-restricted (<0.60) vs systemic LOF-tolerant (>=0.60)
    parts.append(
        f'<rect x="{bx}" y="{by}" width="{xb(0.60) - bx:.1f}" height="{bh_p}" fill="#fef2f2" opacity="0.7"/>'
    )
    parts.append(
        f'<rect x="{xb(0.60):.1f}" y="{by}" width="{bx + bw_p - xb(0.60):.1f}" height="{bh_p}" fill="#f0fdf4" opacity="0.6"/>'
    )
    parts.append(
        _t(
            (bx + xb(0.60)) / 2,
            by + 13,
            "Constrained (<0.60)",
            size=9.0,
            weight="700",
            fill="#991b1b",
            anchor="middle",
        )
    )
    parts.append(
        _t(
            (xb(0.60) + bx + bw_p) / 2,
            by + 13,
            "LOF-Tolerant Band (>=0.60, Systemic/Topical Viable)",
            size=9.0,
            weight="700",
            fill="#166534",
            anchor="middle",
        )
    )

    for xv in (0.0, 0.5, 0.6, 1.0, 1.5, 2.0):
        px = xb(xv)
        is_cut = abs(xv - 0.6) < 1e-6
        dash_attr = ' stroke-dasharray="4,3"' if is_cut else ""
        stroke_col = "#dc2626" if is_cut else "#e2e8f0"
        stroke_w = "1.4" if is_cut else "1"
        parts.append(
            f'<line x1="{px:.1f}" y1="{by}" x2="{px:.1f}" y2="{by + bh_p}" '
            f'stroke="{stroke_col}" stroke-width="{stroke_w}"{dash_attr}/>'
        )
        if not is_cut:
            parts.append(
                _t(px, by + bh_p + 15, f"{xv:.1f}", size=9.6, fill="#475569", anchor="middle")
            )
    parts.append(
        f'<rect x="{bx}" y="{by}" width="{bw_p}" height="{bh_p}" fill="none" stroke="#94a3b8" stroke-width="1"/>'
    )
    parts.append(
        _t(
            bx + bw_p / 2,
            by + bh_p + 34,
            "gnomAD Loss-of-Function Observed/Expected Upper Bound (LOEUF)",
            size=10.2,
            weight="600",
            fill="#334155",
            anchor="middle",
        )
    )

    callout_offsets: dict[str, tuple[float, float]] = {
        "KIT": (0.0, -15.0),
        "WNT5A": (-4.0, 19.0),
        "CDH1": (-16.0, -15.0),
        "EDNRB": (24.0, 19.0),
        "CSF1": (0.0, -15.0),
        "CSF1R": (-10.0, 19.0),
        "CXCR4": (-10.0, -15.0),
        "IFNG": (-4.0, 19.0),
        "IL7R": (8.0, -15.0),
        "CXCL9": (0.0, 19.0),
        "IL15RA": (0.0, -15.0),
        "MIF": (0.0, 19.0),
        "CD274": (-12.0, -15.0),
        "TGFBR1": (-12.0, 19.0),
        "PDCD1": (12.0, -15.0),
        "JAK1": (-6.0, -15.0),
        "NOTCH1": (-4.0, 20.0),
        "S1PR1": (10.0, -19.0),
        "KDR": (14.0, 22.0),
    }
    class_rows = [
        (
            "Class1_Trophic_Adhesion_Pigment",
            "Class 1\nTrophic / Adhesion",
            "#059669",
            ("KIT", "WNT5A", "CDH1", "EDNRB"),
        ),
        (
            "Class2_Immune_Effector_Escape",
            "Class 2\nImmune / Escape",
            "#2563eb",
            ("CSF1", "CSF1R", "CXCR4", "IFNG", "IL7R", "CXCL9", "IL15RA", "MIF"),
        ),
        (
            "Class3_Checkpoint_Regulatory",
            "Class 3\nCheckpoints",
            "#7c3aed",
            ("TGFBR1", "PDCD1", "CD274"),
        ),
        (
            "Class4_JAK_STAT_Vascular",
            "Class 4\nJAK-STAT / Vasc.",
            "#475569",
            ("NOTCH1", "KDR", "JAK1", "S1PR1"),
        ),
    ]
    top_pad = 22.0
    rh = (bh_p - top_pad) / len(class_rows)
    for idx, (ckey, clbl, ccol, callout_genes) in enumerate(class_rows):
        ymid = by + top_pad + (idx + 0.50) * rh
        l1, l2 = clbl.split("\n")

        vals = sorted(
            [
                (float(r["gnomad_loeuf"]), sym)
                for sym, r in per_gene.items()
                if r["functional_class"] == ckey and r["gnomad_loeuf"] is not None
            ]
        )
        if not vals:
            continue
        med_v = (
            vals[len(vals) // 2][0]
            if len(vals) % 2 == 1
            else 0.5 * (vals[len(vals) // 2 - 1][0] + vals[len(vals) // 2][0])
        )

        # Clean 3-line left y-axis label with median readout (zero in-plot label overlap)
        parts.append(
            _t(bx - 10, ymid - 9, l1, size=9.6, weight="700", fill="#0f172a", anchor="end")
        )
        parts.append(_t(bx - 10, ymid + 3, l2, size=8.6, fill="#64748b", anchor="end"))
        parts.append(
            _t(
                bx - 10,
                ymid + 15,
                f"median {med_v:.2f}",
                size=8.4,
                weight="700",
                fill=ccol,
                anchor="end",
            )
        )

        # Vertical median marker bar inside strip
        parts.append(
            f'<line x1="{xb(med_v):.1f}" y1="{ymid - 16:.1f}" x2="{xb(med_v):.1f}" y2="{ymid + 16:.1f}" stroke="{ccol}" stroke-width="2.4"/>'
        )

        # Dots with slight deterministic vertical jitter + collision-free curated callouts
        for j, (v, sym) in enumerate(vals):
            jy = ymid + ((j % 3) - 1) * 5.8
            r_dot = 4.5 if sym in callout_genes else 3.1
            op = "0.95" if sym in callout_genes else "0.50"
            parts.append(
                f'<circle cx="{xb(v):.1f}" cy="{jy:.1f}" r="{r_dot}" fill="{ccol}" stroke="#ffffff" stroke-width="0.9" opacity="{op}"/>'
            )
            if sym in callout_genes:
                dx_lbl, dy_lbl = callout_offsets.get(sym, (0.0, -15.0))
                parts.append(
                    _t(
                        xb(v) + dx_lbl,
                        ymid + dy_lbl,
                        sym,
                        size=8.3,
                        weight="700",
                        fill="#1e293b",
                        anchor="middle",
                    )
                )

    parts.append(
        _t(
            748,
            491,
            "Note: CCR5 & IL2RG have uncomputed gnomAD LOEUF (single-exon / X-linked); CCR5 delta32 is a benign human knockout.",
            size=9.1,
            fill="#64748b",
        )
    )

    # =========================================================================
    # PANEL C: ClinicalTrials.gov v2 Human Depigmentation Safety Proof (G4 PASS)
    # =========================================================================
    parts.append(
        _t(
            38,
            546,
            "C. ClinicalTrials.gov v2 Posted Human Depigmentation AE Proof (N=9,575)",
            size=13.8,
            weight="700",
            fill="#0f172a",
        )
    )
    parts.append(
        _t(
            38,
            564,
            "G4 PASS: Clean Zero-Onc escape drugs = 0/6,350 (0.00%) pigment AEs vs. KIT-colliding CSF1R TKIs = 94/3,225 (2.91%)",
            size=9.8,
            fill="#475569",
        )
    )

    # Horizontal bar chart of pigment AE rate (%) for top audited drugs + clean summary rows
    c_rows = [
        ("PAZOPANIB (CSF1R+KIT)", 76, 1525, "#dc2626", "KIT BLOCK"),
        ("PEXIDARTINIB (CSF1R+KIT)", 14, 480, "#dc2626", "KIT BLOCK"),
        ("VATALANIB (CSF1R+KIT)", 1, 211, "#ea580c", "KIT BLOCK"),
        ("SUNITINIB (CSF1R+KIT)", 3, 1009, "#ea580c", "KIT BLOCK"),
        ("MARAVIROC (CCR5)", 0, 2732, "#059669", "CLEAN"),
        ("BASILIXIMAB (IL2RG)", 0, 2346, "#059669", "CLEAN"),
        ("LERONLIMAB (CCR5)", 0, 543, "#059669", "CLEAN"),
        ("AXATILIMAB (CSF1R mAb)", 0, 279, "#059669", "CLEAN"),
        ("BALIXAFORTIDE (CXCR4)", 0, 218, "#059669", "CLEAN"),
        ("EMAPALUMAB (IFNG)", 0, 202, "#059669", "CLEAN"),
    ]
    cx0, cy0, cw_p, ch_p = 198, 588, 476, 286
    c_xmax = 6.2

    def xc(pct: float) -> float:
        return cx0 + (pct / c_xmax) * cw_p

    for xv in (0, 1, 2, 3, 4, 5, 6):
        px = xc(xv)
        parts.append(
            f'<line x1="{px:.1f}" y1="{cy0}" x2="{px:.1f}" y2="{cy0 + ch_p}" stroke="#e2e8f0" stroke-width="1"/>'
        )
        parts.append(_t(px, cy0 + ch_p + 15, f"{xv}%", size=9.6, fill="#475569", anchor="middle"))

    row_hc = ch_p / len(c_rows)
    for idx, (lbl, ev_n, exp_n, col, _status) in enumerate(c_rows):
        ymid = cy0 + (idx + 0.5) * row_hc
        if idx == 4:
            parts.append(
                f'<line x1="38" y1="{ymid - row_hc / 2:.1f}" x2="{cx0 + cw_p}" y2="{ymid - row_hc / 2:.1f}" stroke="#94a3b8" stroke-width="1.1" stroke-dasharray="4,3"/>'
            )
        pct = 100.0 * ev_n / exp_n if exp_n > 0 else 0.0
        parts.append(
            _t(cx0 - 8, ymid + 3.6, lbl, size=9.3, weight="600", fill="#1e293b", anchor="end")
        )
        bw_c = max(xc(pct) - cx0, 4.0 if ev_n > 0 else 2.5)
        parts.append(
            f'<rect x="{cx0}" y="{ymid - row_hc * 0.30:.1f}" width="{bw_c:.1f}" height="{row_hc * 0.60:.1f}" rx="2.5" fill="{col}" opacity="0.9"/>'
        )
        txt_r = f"{ev_n} / {exp_n:,} ({pct:.2f}%)" if ev_n > 0 else f"0 / {exp_n:,} (0.00%)"
        parts.append(
            _t(
                cx0 + bw_c + 7,
                ymid + 3.6,
                txt_r,
                size=9.1,
                weight="700" if ev_n > 0 else "600",
                fill="#991b1b" if ev_n > 0 else "#047857",
            )
        )

    parts.append(
        f'<rect x="{cx0}" y="{cy0}" width="{cw_p}" height="{ch_p}" fill="none" stroke="#94a3b8" stroke-width="1"/>'
    )
    parts.append(
        _t(
            cx0 + cw_p / 2,
            cy0 + ch_p + 34,
            "Posted ClinicalTrials.gov v2 Active-Arm Hypopigmentation / Vitiligo AE Rate (%)",
            size=9.9,
            weight="600",
            fill="#334155",
            anchor="middle",
        )
    )

    # Callout box inside empty right zone of clean rows
    parts.append(
        '<rect x="378" y="732" width="286" height="128" rx="7" fill="#fef2f2" stroke="#fca5a5" stroke-width="1"/>'
    )
    parts.append(
        _t(
            390,
            751,
            "Cross-Modal KIT Depigmentation Proof",
            size=10.1,
            weight="700",
            fill="#991b1b",
        )
    )
    parts.append(
        _t(390, 769, "\u2022 Human genetics (G1a): KIT LOF = Piebaldism", size=9.2, fill="#7f1d1d")
    )
    parts.append(
        _t(
            390,
            785,
            "\u2022 Seal #30 (N6): IFN-\u03b3 strips KIT in 4/4 donors",
            size=9.2,
            fill="#7f1d1d",
        )
    )
    parts.append(
        _t(
            390,
            801,
            "\u2022 CT.gov v2 (G4): KIT-colliding CSF1R TKIs =",
            size=9.2,
            weight="600",
            fill="#991b1b",
        )
    )
    parts.append(
        _t(
            390,
            817,
            f"  {g4['kit_collision_total_pigment_events']}/{g4['kit_collision_total_active_exposures']:,} (2.91%) clinical depigmentation AEs",
            size=9.2,
            weight="700",
            fill="#b91c1c",
        )
    )
    parts.append(
        _t(
            390,
            833,
            f"\u2022 Clean escape drugs: {g4['clean_total_pigment_events']}/{g4['clean_total_active_exposures']:,} (0.00%, p=1.5e-45)",
            size=9.2,
            weight="700",
            fill="#047857",
        )
    )
    parts.append(
        _t(390, 849, "  (selective AXATILIMAB mAb spares KIT: 0/279)", size=9.0, fill="#334155")
    )

    # =========================================================================
    # PANEL D: Unified 5-Tier Translational Delivery & Repurposing Matrix (G5)
    # =========================================================================
    parts.append(
        _t(
            748,
            546,
            "D. Unified 5-Tier Actionable Delivery & Preclinical Portfolio (G5 PASS)",
            size=13.8,
            weight="700",
            fill="#0f172a",
        )
    )
    parts.append(
        _t(
            748,
            564,
            "Integrating Seal #30 (spatial/escape) + Seal #31 (genetics/LOEUF/CT.gov) across zero-trial white-space circuits",
            size=9.8,
            fill="#475569",
        )
    )

    d_rows = [
        (
            "MIF->CD74",
            "Tier 1",
            "#059669",
            "0.78",
            "IGURATIMOD (Appr., MIF 2.16)",
            "Systemic or topical viable",
        ),
        (
            "CCL5->CCR5",
            "Tier 2",
            "#2563eb",
            "1.16*",
            "MARAVIROC (Appr.), LERONLIMAB",
            "Topical/local (0/3,275 pigm.)",
        ),
        (
            "CXCL12->CXCR4",
            "Tier 2",
            "#2563eb",
            "0.53",
            "MAVORIXAFOR (Appr.), BALIXAF.",
            "Topical/local (HSC mob. limit)",
        ),
        (
            "CSF1->CSF1R",
            "Tier 2",
            "#2563eb",
            "0.32",
            "AXATILIMAB mAb (KIT TKIs BLK)",
            "Local only (ALSP / LFT limit)",
        ),
        (
            "IFNG->IFNGR1",
            "Tier 2",
            "#2563eb",
            "0.92",
            "EMAPALUMAB (Appr.), FONTOLIZ.",
            "Local/short-course (inf. SAE)",
        ),
        (
            "IL2RG (Matrix)",
            "Tier 2",
            "#2563eb",
            "\u2014",
            "BASILIXIMAB (Appr., IL2RA/G)",
            "Local/short-course (SCID/inf.)",
        ),
        (
            "KITLG->KIT",
            "Tier 3",
            "#dc2626",
            "0.23",
            "35 antagonists BLOCKED",
            "Mendelian piebaldism \u00b7 NO ANT.",
        ),
        (
            "EDN1/3->EDNRB",
            "Tier 3",
            "#dc2626",
            "0.58",
            "7 antagonists BLOCKED",
            "Waardenburg 4 \u00b7 NO ANTAGONIST",
        ),
        (
            "WNT5A->FZD1",
            "Tier 3",
            "#dc2626",
            "0.37",
            "0 antagonists (conserved Wnt)",
            "Stabilize/protect \u00b7 NO ANT.",
        ),
        (
            "CDH1->CDH1",
            "Tier 3",
            "#dc2626",
            "0.55",
            "0 antagonists (E-cadherin)",
            "Shield anchorage \u00b7 NO ANT.",
        ),
        (
            "CXCL9->CXCR3",
            "Tier 4",
            "#64748b",
            "1.23",
            "0 Zero-Onc Phase >=2 drugs",
            "De novo probe / biologic",
        ),
        (
            "IL15RA (Matrix)",
            "Tier 4",
            "#64748b",
            "1.49",
            "0 Zero-Onc Phase >=2 drugs",
            "De novo / trans-pres. block",
        ),
        (
            "IL7R / IL21R",
            "Tier 4",
            "#64748b",
            "1.06/0.53",
            "0 Zero-Onc in OT 26.09",
            "Dual gamma-c escape discovery",
        ),
    ]

    hdr_y = 594
    parts.append(_t(746, hdr_y, "Circuit / Target", size=9.1, weight="700", fill="#334155"))
    parts.append(_t(856, hdr_y, "Tier", size=9.1, weight="700", fill="#334155", anchor="middle"))
    parts.append(
        _t(913, hdr_y, "min LOEUF", size=8.8, weight="700", fill="#334155", anchor="middle")
    )
    parts.append(_t(950, hdr_y, "Zero-Onc Lead / Guard", size=9.1, weight="700", fill="#334155"))
    parts.append(
        _t(1172, hdr_y, "Delivery & Safety Guidance", size=9.1, weight="700", fill="#334155")
    )
    parts.append('<line x1="744" y1="601" x2="1404" y2="601" stroke="#94a3b8" stroke-width="1"/>')

    y0_d = 620.0
    dy_d = 23.6
    for i, (cid, tier_s, tcol, loe, lead_s, guide_s) in enumerate(d_rows):
        ry = y0_d + i * dy_d
        if i in (1, 6, 10):
            parts.append(
                f'<line x1="744" y1="{ry - 13:.1f}" x2="1404" y2="{ry - 13:.1f}" stroke="#cbd5e1" stroke-width="1" stroke-dasharray="3,2"/>'
            )
        if i % 2 == 1:
            parts.append(
                f'<rect x="744" y="{ry - 12:.1f}" width="660" height="{dy_d:.1f}" fill="#f8fafc"/>'
            )
        parts.append(_t(746, ry + 3.5, cid, size=9.3, weight="700", fill="#0f172a"))
        parts.append(
            f'<rect x="830" y="{ry - 9:.1f}" width="52" height="17" rx="8" fill="{tcol}"/>'
        )
        parts.append(
            _t(856, ry + 3, tier_s, size=8.4, weight="700", fill="#ffffff", anchor="middle")
        )
        parts.append(
            _t(913, ry + 3.5, loe, size=8.5, weight="600", fill="#334155", anchor="middle")
        )
        parts.append(_t(950, ry + 3.5, lead_s, size=8.8, weight="600", fill="#1e293b"))
        parts.append(_t(1172, ry + 3.5, guide_s, size=8.7, fill="#475569"))

    parts.append(
        _t(
            746,
            933,
            "*CCL5 LOEUF=1.16 (CCR5 delta32 benign human KO). All leads are computational hypotheses (< perturbation_in_vitro) needing ex-vivo testing.",
            size=8.7,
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
    print(f"Wrote Figure 15 SVG: {OUT_SVG} ({len(svg_text):,} bytes)")


if __name__ == "__main__":
    main()
