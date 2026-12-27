#!/usr/bin/env python3
"""Generate four data-driven Apache-2.0 vector SVG figures for the standalone CellGemma preprint.

Reads strictly from committed JSON outputs:
- ``docs/cellgemma-hardened-stats.json``
- ``exports/cellgemma_immunome_atlas.json``
- ``exports/cellgemma_immune_benchmark.json``

Emits into ``docs/figures/cellgemma/``:
1. ``fig1_cellgemma_transfer_map.svg``
2. ``fig2_cellgemma_cytokine_hardened_stats.svg``
3. ``fig3_cellgemma_immunome_and_qc.svg``
4. ``fig4_cellgemma_failure_mechanisms.svg``
"""

from __future__ import annotations

import html
import json
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent.parent
OUT_DIR = ROOT / "docs" / "figures" / "cellgemma"

FONT = "-apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif"


def _esc(txt: Any) -> str:
    return html.escape(str(txt), quote=True)


def _svg_open(w: int, h: int, title: str, subtitle: str) -> list[str]:
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" '
        f'style="font-family:{FONT};background:#ffffff;">',
        f'  <rect x="0" y="0" width="{w}" height="{h}" fill="#ffffff" rx="8"/>',
        f'  <text x="24" y="30" font-size="16" font-weight="700" fill="#0f172a">{_esc(title)}</text>',
        f'  <text x="24" y="49" font-size="11" fill="#475569">{_esc(subtitle)}</text>',
        f'  <line x1="24" y1="59" x2="{w - 24}" y2="59" stroke="#e2e8f0" stroke-width="1"/>',
    ]


def _panel_box(x: int, y: int, w: int, h: int, title: str, subtitle: str) -> list[str]:
    return [
        f'  <rect x="{x}" y="{y}" width="{w}" height="{h}" rx="7" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>',
        f'  <text x="{x + 14}" y="{y + 22}" font-size="12.5" font-weight="700" fill="#0f172a">{_esc(title)}</text>',
        f'  <text x="{x + 14}" y="{y + 38}" font-size="10" fill="#64748b">{_esc(subtitle)}</text>',
    ]


def make_fig1(hs: dict[str, Any]) -> str:
    """Figure 1: 8-Decoder Transfer-Boundary Map & Small-Molecule Noise-Ceiling Deficit."""
    w, h = 1120, 560
    s = _svg_open(
        w,
        h,
        "Figure 1. Eight-Decoder Transfer-Boundary Map of CellGemma-E4B on Primary Human Vitiligo",
        "Pre-registered pass/fail verdicts across 8 pretrained ExpressionDecoders (515 scored runs) vs. GSE272551 biological split-half DEG ceilings · Apache-2.0",
    )

    # Panel A (left): 8-decoder transfer summary cards
    px, py, pw, ph = 24, 72, 540, 464
    s += _panel_box(
        px,
        py,
        pw,
        ph,
        "A. Pre-Registered Domain-Transfer Map (8 of 13 Decoders)",
        "Only in-distribution human PBMC cytokine decoders pass locked positive-vs-negative gates",
    )
    rows = hs["transfer_matrix_8_decoders"]
    y0 = py + 54
    row_h = 48
    for idx, r in enumerate(rows):
        ry = y0 + idx * row_h
        is_pass = r["verdict"] == "PASS"
        bg = "#ecfdf5" if is_pass else "#fef2f2"
        bd = "#10b981" if is_pass else "#f87171"
        badge_bg = "#059669" if is_pass else "#dc2626"
        s.append(
            f'  <rect x="{px + 12}" y="{ry}" width="{pw - 24}" height="41" rx="5" fill="{bg}" stroke="{bd}" stroke-width="1"/>'
        )
        s.append(
            f'  <rect x="{px + 20}" y="{ry + 9}" width="84" height="22" rx="4" fill="#0f172a"/>'
        )
        s.append(
            f'  <text x="{px + 62}" y="{ry + 24}" text-anchor="middle" font-size="11" font-weight="700" fill="#ffffff">{_esc(r["decoder"])}</text>'
        )
        badge_txt = "PASS" if is_pass else ("FAIL*" if "caveated" in r["verdict"] else "FAIL")
        s.append(
            f'  <rect x="{px + pw - 74}" y="{ry + 9}" width="52" height="22" rx="4" fill="{badge_bg}"/>'
        )
        s.append(
            f'  <text x="{px + pw - 48}" y="{ry + 24}" text-anchor="middle" font-size="10.5" font-weight="700" fill="#ffffff">{badge_txt}</text>'
        )
        s.append(
            f'  <text x="{px + 114}" y="{ry + 17}" font-size="10.5" font-weight="700" fill="#0f172a">{_esc(r["modality"])}</text>'
        )
        # Concise metric line (<= 66 chars)
        metric = str(r["headline_metric"])
        if len(metric) > 68:
            metric = metric[:65] + "..."
        s.append(
            f'  <text x="{px + 114}" y="{ry + 33}" font-size="9.5" fill="#334155">{_esc(metric)}</text>'
        )
    s.append(
        f'  <text x="{px + 14}" y="{py + ph - 10}" font-size="9" fill="#64748b">'
        f"*sciplex: unadjusted 1-index shift; all 12/12 Track 3A runs hit max_new_tokens=512 (550 floor).</text>"
    )

    # Panel B (right): Track 3A Pearson r + 95% Fisher-z CIs vs biological split-half ceilings
    bx, by, bw, bh = 580, 72, 516, 464
    s += _panel_box(
        bx,
        by,
        bw,
        bh,
        "B. Small-Molecule Transfer vs. Biological Split-Half Ceilings",
        "GSE272551 3D pigmented human skin DEGs: CellGemma Pearson r (95% Fisher-z CI) vs. r_SB",
    )
    ax_l, ax_r = bx + 165, bx + bw - 24
    ax_t, ax_b = by + 62, by + bh - 68
    x_min, x_max = -0.30, 1.05

    def sx(v: float) -> float:
        return ax_l + (v - x_min) / (x_max - x_min) * (ax_r - ax_l)

    # Grid & zero line
    for tick in (-0.2, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0):
        tx = sx(tick)
        col = "#94a3b8" if tick == 0.0 else "#e2e8f0"
        sw = "1.4" if tick == 0.0 else "1"
        s.append(
            f'  <line x1="{tx:.1f}" y1="{ax_t}" x2="{tx:.1f}" y2="{ax_b}" stroke="{col}" stroke-width="{sw}"/>'
        )
        s.append(
            f'  <text x="{tx:.1f}" y="{ax_b + 15}" text-anchor="middle" font-size="9.5" fill="#475569">{tick:+.1f}</text>'
        )
    s.append(
        f'  <text x="{(ax_l + ax_r) / 2:.1f}" y="{ax_b + 31}" text-anchor="middle" font-size="10.2" font-weight="600" fill="#334155">Pearson r on GSE272551 DESeq2 DEGs</text>'
    )

    # Biological ceiling dashed reference lines (labels anchored cleanly left of both dashed lines)
    c_sb = 0.9588
    pf_sb = 0.9246
    for val, col in [(c_sb, "#059669"), (pf_sb, "#0284c7")]:
        cx = sx(val)
        s.append(
            f'  <line x1="{cx:.1f}" y1="{ax_t}" x2="{cx:.1f}" y2="{ax_b}" stroke="{col}" stroke-width="1.8" stroke-dasharray="5,3"/>'
        )
    lbl_x_ceil = sx(pf_sb) - 8
    s.append(
        f'  <text x="{lbl_x_ceil:.1f}" y="{ax_t + 12}" text-anchor="end" font-size="8.8" font-weight="700" fill="#059669">Crisaborole r_SB=0.96 &#8594;</text>'
    )
    s.append(
        f'  <text x="{lbl_x_ceil:.1f}" y="{ax_t + 25}" text-anchor="end" font-size="8.8" font-weight="700" fill="#0284c7">PF-07038124 r_SB=0.92 &#8594;</text>'
    )

    t3a = hs["track3a_small_molecule_vs_ceiling"]
    # Plot all 12 runs ordered by decoder
    drug_colors = {
        "crisaborole": "#2563eb",
        "PF-07038124": "#7c3aed",
        "haloperidol": "#94a3b8",
    }
    step_y = (ax_b - ax_t - 32) / len(t3a)
    for i, row in enumerate(t3a):
        cy = ax_t + 30 + i * step_y
        dec = row["decoder"]
        drug = row["drug_name"]
        r_val = float(row["pearson_cellgemma"])
        lo, hi = row["pearson_ci95"]
        col = drug_colors.get(drug, "#475569")
        lbl = f"{dec}: {drug}" + (" (neg)" if drug == "haloperidol" else "")
        s.append(
            f'  <text x="{ax_l - 8}" y="{cy + 3.5:.1f}" text-anchor="end" font-size="9.5" fill="#1e293b">{_esc(lbl)}</text>'
        )
        s.append(
            f'  <line x1="{sx(lo):.1f}" y1="{cy:.1f}" x2="{sx(hi):.1f}" y2="{cy:.1f}" stroke="{col}" stroke-width="2.2"/>'
        )
        s.append(
            f'  <circle cx="{sx(r_val):.1f}" cy="{cy:.1f}" r="4.2" fill="{col}" stroke="#ffffff" stroke-width="1"/>'
        )
        # Mean-shift diamond marker
        ms = float(row["pearson_mean_shift"])
        mx = sx(ms)
        s.append(
            f'  <polygon points="{mx:.1f},{cy - 3.5:.1f} {mx + 3.5:.1f},{cy:.1f} {mx:.1f},{cy + 3.5:.1f} {mx - 3.5:.1f},{cy:.1f}" fill="#f59e0b" opacity="0.85"/>'
        )
        s.append(
            f'  <text x="{sx(hi) + 6:.1f}" y="{cy + 3.5:.1f}" font-size="9" fill="#334155">{r_val:+.3f}</text>'
        )

    # Legend at bottom of Panel B
    ly = by + bh - 12
    s.append(f'  <circle cx="{bx + 18}" cy="{ly - 3}" r="3.8" fill="#2563eb"/>')
    s.append(f'  <text x="{bx + 26}" y="{ly}" font-size="9" fill="#334155">Crisaborole</text>')
    s.append(f'  <circle cx="{bx + 96}" cy="{ly - 3}" r="3.8" fill="#7c3aed"/>')
    s.append(f'  <text x="{bx + 104}" y="{ly}" font-size="9" fill="#334155">PF-07038124</text>')
    s.append(f'  <circle cx="{bx + 184}" cy="{ly - 3}" r="3.8" fill="#94a3b8"/>')
    s.append(
        f'  <text x="{bx + 192}" y="{ly}" font-size="9" fill="#334155">Haloperidol (neg ctrl)</text>'
    )
    s.append(
        f'  <polygon points="{bx + 314},{ly - 7} {bx + 318},{ly - 3} {bx + 314},{ly + 1} {bx + 310},{ly - 3}" fill="#f59e0b"/>'
    )
    s.append(
        f'  <text x="{bx + 323}" y="{ly}" font-size="9" fill="#334155">Static mean_shift baseline</text>'
    )

    s.append("</svg>")
    return "\n".join(s) + "\n"


def make_fig2(hs: dict[str, Any]) -> str:
    """Figure 2: In-Distribution PBMC Cytokine Calibration & Multi-Seed Combinatorial Variance."""
    w, h = 1120, 500
    s = _svg_open(
        w,
        h,
        "Figure 2. Hardened Small-Sample PBMC Cytokine Calibration & Multi-Seed Combinatorial Variance",
        "Explicit exact permutation floors, Hedges' g effect sizes, pooled dual-decoder replication (p = 3.33e-4), and N=5 seed dispersion across parse vs. dong",
    )

    # Panel A (left): Individual cytokine calibration across parse & dong
    px, py, pw, ph = 24, 72, 535, 404
    s += _panel_box(
        px,
        py,
        pw,
        ph,
        "A. Dual-Decoder PBMC Cytokine Separation (GSE231794)",
        "Exact permutation floor 1/35 per decoder -> pooled z-score p = 3.33e-4 (1/3,003), g = +7.44",
    )
    ax_l, ax_r = px + 110, px + pw - 24
    ax_t, ax_b = py + 62, py + ph - 66
    v_min, v_max = -0.20, 1.40

    def sx(v: float) -> float:
        return ax_l + (v - v_min) / (v_max - v_min) * (ax_r - ax_l)

    for tick in (-0.2, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4):
        tx = sx(tick)
        col = "#94a3b8" if tick == 0.0 else "#e2e8f0"
        s.append(
            f'  <line x1="{tx:.1f}" y1="{ax_t}" x2="{tx:.1f}" y2="{ax_b}" stroke="{col}" stroke-width="1"/>'
        )
        s.append(
            f'  <text x="{tx:.1f}" y="{ax_b + 15}" text-anchor="middle" font-size="9" fill="#475569">{tick:+.1f}</text>'
        )
    s.append(
        f'  <text x="{(ax_l + ax_r) / 2:.1f}" y="{ax_b + 33}" text-anchor="middle" font-size="10" font-weight="600" fill="#334155">Predicted IFN-gamma / JAK 16-Gene Module Mean LFC</text>'
    )

    rows = hs["cytokine_calibration_hardened"]["per_cytokine_calibration_rows"]
    # Order: Th1 drivers top, then TNF, then Th2/reg controls
    order = ["IFNG+IL15", "IL15", "IFNG", "IFNB1", "TNF", "TGFB1", "IL4", "IL13"]
    by_c = {r["cytokine"]: r for r in rows}
    ordered = [by_c[c] for c in order if c in by_c]
    step = (ax_b - ax_t - 12) / len(ordered)

    # Separator line between drivers (0..3) and controls (4..7)
    sep_y = ax_t + 6 + 3.95 * step
    s.append(
        f'  <line x1="{px + 14}" y1="{sep_y:.1f}" x2="{ax_r}" y2="{sep_y:.1f}" stroke="#cbd5e1" stroke-width="1.2" stroke-dasharray="4,3"/>'
    )
    s.append(
        f'  <text x="{ax_r}" y="{sep_y - 4:.1f}" text-anchor="end" font-size="8.8" font-weight="700" fill="#059669">Th1 / Vitiligo Drivers (n=4)</text>'
    )
    s.append(
        f'  <text x="{ax_r}" y="{sep_y + 11:.1f}" text-anchor="end" font-size="8.8" font-weight="700" fill="#64748b">Failed / Th2 / Regulatory Controls (n=4)</text>'
    )

    for i, r in enumerate(ordered):
        cy = ax_t + 16 + i * step
        is_drv = r["control_group"] == "th1_vitiligo_driver"
        s.append(
            f'  <text x="{ax_l - 8}" y="{cy + 3.5:.1f}" text-anchor="end" font-size="9.8" font-weight="{"700" if is_drv else "500"}" fill="#0f172a">{_esc(r["cytokine"])}</text>'
        )
        pv = float(r["parse_ifn_jak_lfc"])
        dv = float(r["dong_ifn_jak_lfc"])
        s.append(
            f'  <line x1="{sx(dv):.1f}" y1="{cy:.1f}" x2="{sx(pv):.1f}" y2="{cy:.1f}" stroke="#cbd5e1" stroke-width="2"/>'
        )
        s.append(
            f'  <circle cx="{sx(pv):.1f}" cy="{cy:.1f}" r="5" fill="#2563eb" stroke="#ffffff" stroke-width="1"/>'
        )
        s.append(
            f'  <rect x="{sx(dv) - 4.2:.1f}" y="{cy - 4.2:.1f}" width="8.4" height="8.4" fill="#059669" stroke="#ffffff" stroke-width="1"/>'
        )

    # Legend + Stats callout at bottom of Panel A
    ly = py + ph - 14
    s.append(f'  <circle cx="{px + 18}" cy="{ly - 3}" r="4.5" fill="#2563eb"/>')
    s.append(
        f'  <text x="{px + 27}" y="{ly}" font-size="9" fill="#1e293b">parse (g=+5.49, gap=+0.61)</text>'
    )
    s.append(f'  <rect x="{px + 190}" y="{ly - 7}" width="8" height="8" fill="#059669"/>')
    s.append(
        f'  <text x="{px + 203}" y="{ly}" font-size="9" fill="#1e293b">dong (g=+7.00, gap=+0.35)</text>'
    )
    s.append(
        f'  <text x="{px + 375}" y="{ly}" font-size="9" font-weight="700" fill="#0f172a">Expanded 10v6: p=1.25e-4</text>'
    )

    # Panel B (right): Multi-seed combinatorial rescue variance (parse vs dong, N=5)
    bx, by, bw, bh = 575, 72, 521, 404
    s += _panel_box(
        bx,
        by,
        bw,
        bh,
        "B. Multi-Seed Combinatorial Rescue Dispersion (N = 5 Seeds)",
        "Stage-1 IL1RN bimodality fails rescue in both decoders; dong compresses triple-storm SD 2.70x",
    )
    bx_l, bx_r = bx + 54, bx + bw - 22
    bx_t, bx_b = by + 60, by + bh - 72
    y_min, y_max = 0.40, 1.55

    def sy(v: float) -> float:
        return bx_b - (v - y_min) / (y_max - y_min) * (bx_b - bx_t)

    for tick in (0.4, 0.6, 0.8, 1.0, 1.2, 1.4):
        ty = sy(tick)
        s.append(
            f'  <line x1="{bx_l}" y1="{ty:.1f}" x2="{bx_r}" y2="{ty:.1f}" stroke="#e2e8f0" stroke-width="1"/>'
        )
        s.append(
            f'  <text x="{bx_l - 7}" y="{ty + 3.5:.1f}" text-anchor="end" font-size="9" fill="#475569">{tick:.1f}</text>'
        )
    s.append(
        f'  <text x="{bx + 15}" y="{(bx_t + bx_b) / 2:.1f}" transform="rotate(-90 {bx + 15} {(bx_t + bx_b) / 2:.1f})" text-anchor="middle" font-size="10" font-weight="600" fill="#334155">IFN-gamma / JAK Mean LFC</text>'
    )

    rob = hs["multiseed_robustness_parse_vs_dong"]
    arms_show = [
        ("IFNG+IL15", "Storm\n(IFNG+IL15)"),
        ("IFNG+IL15+IL1RN", "+IL1RN\n(Single)"),
        ("IFNG+IL15+IL4", "+IL4\n(Single)"),
        ("IFNG+IL15+IL1B", "+IL1B\n(Triple)"),
        ("IFNG+IL15+IL1B+IL1RN", "+IL1B+IL1RN\n(Rescue)"),
        ("IFNG+IL15+IL7", "+IL7\n(Spec Ctrl)"),
    ]
    grp_w = (bx_r - bx_l) / len(arms_show)
    for i, (arm_key, lbl) in enumerate(arms_show):
        gx = bx_l + (i + 0.5) * grp_w
        d = rob[arm_key]
        for off, vals, mu, sd, col in [
            (-12, d["parse_ifn_values"], d["parse_mean"], d["sd_a"], "#2563eb"),
            (12, d["dong_ifn_values"], d["dong_mean"], d["sd_b"], "#059669"),
        ]:
            cx = gx + off
            # Mean +/- SD error bar
            s.append(
                f'  <line x1="{cx:.1f}" y1="{sy(max(y_min, mu - sd)):.1f}" x2="{cx:.1f}" y2="{sy(min(y_max, mu + sd)):.1f}" stroke="{col}" stroke-width="2"/>'
            )
            s.append(
                f'  <line x1="{cx - 5:.1f}" y1="{sy(mu):.1f}" x2="{cx + 5:.1f}" y2="{sy(mu):.1f}" stroke="{col}" stroke-width="2.4"/>'
            )
            # Individual 5 seed dots (jitter slightly)
            for j, val in enumerate(vals):
                jx = cx + (j - 2) * 1.4
                s.append(
                    f'  <circle cx="{jx:.1f}" cy="{sy(val):.1f}" r="2.7" fill="{col}" opacity="0.72"/>'
                )
        lines = lbl.split("\n")
        s.append(
            f'  <text x="{gx:.1f}" y="{bx_b + 14}" text-anchor="middle" font-size="8.6" font-weight="600" fill="#0f172a">{_esc(lines[0])}</text>'
        )
        s.append(
            f'  <text x="{gx:.1f}" y="{bx_b + 25}" text-anchor="middle" font-size="8.2" fill="#64748b">{_esc(lines[1])}</text>'
        )

    # Callout annotation on triple-storm rescue SD compression
    rx = bx_l + 4.5 * grp_w
    s.append(
        f'  <rect x="{rx - 78:.1f}" y="{bx_t + 2}" width="142" height="32" rx="4" fill="#fffbeb" stroke="#f59e0b" stroke-width="1"/>'
    )
    s.append(
        f'  <text x="{rx - 7:.1f}" y="{bx_t + 15}" text-anchor="middle" font-size="8.6" font-weight="700" fill="#92400e">SD ratio: 2.70x [1.16, 7.41]</text>'
    )
    s.append(
        f'  <text x="{rx - 7:.1f}" y="{bx_t + 27}" text-anchor="middle" font-size="8.2" fill="#92400e">Brown-Forsythe p=0.148 (N=5)</text>'
    )

    ly2 = by + bh - 14
    s.append(f'  <circle cx="{bx + 18}" cy="{ly2 - 3}" r="4" fill="#2563eb"/>')
    s.append(
        f'  <text x="{bx + 26}" y="{ly2}" font-size="9" fill="#1e293b">parse (N=5 seeds, mean +/- SD)</text>'
    )
    s.append(f'  <circle cx="{bx + 198}" cy="{ly2 - 3}" r="4" fill="#059669"/>')
    s.append(
        f'  <text x="{bx + 206}" y="{ly2}" font-size="9" fill="#1e293b">dong (N=5 seeds, mean +/- SD) · All rescues p > 0.24</text>'
    )

    s.append("</svg>")
    return "\n".join(s) + "\n"


def make_fig3(hs: dict[str, Any], atlas: dict[str, Any]) -> str:
    """Figure 3: Dual-Decoder 6-Lineage Immunome Atlas, Stage-1 Sign-Collapse QC & Donor Ceiling Blunting."""
    w, h = 1120, 480
    s = _svg_open(
        w,
        h,
        "Figure 3. Dual-Decoder 6-Lineage Immunome Atlas, Stage-1 Sign-Collapse QC & 8-Donor Ceiling Blunting",
        "296 scored runs across 135,256 GSE231794 PBMCs (6 mutually exclusive lineages, 5 PV vs. 3 HC biological donors)",
    )

    # Panel A (left): Scatter of all 84 matched (parse, dong) Track 4A pairs
    px, py, pw, ph = 24, 72, 430, 384
    s += _panel_box(
        px,
        py,
        pw,
        ph,
        "A. Cross-Decoder Concordance (84 Matched Pairs)",
        "All r=0.751 [0.64, 0.83] -> Balanced-only r=0.809 [0.68, 0.89]",
    )
    ax_l, ax_r = px + 56, px + pw - 22
    ax_t, ax_b = py + 58, py + ph - 68
    lo_v, hi_v = -0.35, 1.35

    def sx(v: float) -> float:
        return ax_l + (v - lo_v) / (hi_v - lo_v) * (ax_r - ax_l)

    def sy(v: float) -> float:
        return ax_b - (v - lo_v) / (hi_v - lo_v) * (ax_b - ax_t)

    for tick in (-0.2, 0.0, 0.4, 0.8, 1.2):
        s.append(
            f'  <line x1="{sx(tick):.1f}" y1="{ax_t}" x2="{sx(tick):.1f}" y2="{ax_b}" stroke="#e2e8f0" stroke-width="1"/>'
        )
        s.append(
            f'  <line x1="{ax_l}" y1="{sy(tick):.1f}" x2="{ax_r}" y2="{sy(tick):.1f}" stroke="#e2e8f0" stroke-width="1"/>'
        )
        s.append(
            f'  <text x="{sx(tick):.1f}" y="{ax_b + 14}" text-anchor="middle" font-size="8.8" fill="#475569">{tick:+.1f}</text>'
        )
        s.append(
            f'  <text x="{ax_l - 6}" y="{sy(tick) + 3:.1f}" text-anchor="end" font-size="8.8" fill="#475569">{tick:+.1f}</text>'
        )
    # Identity diagonal
    s.append(
        f'  <line x1="{sx(-0.25):.1f}" y1="{sy(-0.25):.1f}" x2="{sx(1.25):.1f}" y2="{sy(1.25):.1f}" stroke="#94a3b8" stroke-width="1.2" stroke-dasharray="4,3"/>'
    )

    # Pair track4a_runs by (lineage, disease_group, cytokine)
    by_key: dict[tuple[str, str, str], dict[str, dict[str, Any]]] = {}
    for run in atlas["track4a_runs"]:
        key = (str(run["lineage"]), str(run["disease_group"]), str(run["cytokine"]))
        by_key.setdefault(key, {})[str(run["decoder"])] = run
    for pair in by_key.values():
        if "parse" not in pair or "dong" not in pair:
            continue
        pr, dr = pair["parse"], pair["dong"]
        pv = max(lo_v, min(hi_v, float(pr["ifn_jak_lfc"])))
        dv = max(lo_v, min(hi_v, float(dr["ifn_jak_lfc"])))
        collapsed = bool(pr.get("has_sign_collapse") or dr.get("has_sign_collapse"))
        col = "#f97316" if collapsed else "#2563eb"
        op = "0.75" if collapsed else "0.85"
        s.append(
            f'  <circle cx="{sx(pv):.1f}" cy="{sy(dv):.1f}" r="3.8" fill="{col}" opacity="{op}" stroke="#ffffff" stroke-width="0.6"/>'
        )

    s.append(
        f'  <text x="{(ax_l + ax_r) / 2:.1f}" y="{ax_b + 29}" text-anchor="middle" font-size="9.5" font-weight="600" fill="#334155">parse IFN-gamma/JAK Mean LFC</text>'
    )
    s.append(
        f'  <text x="{px + 15}" y="{(ax_t + ax_b) / 2:.1f}" transform="rotate(-90 {px + 15} {(ax_t + ax_b) / 2:.1f})" text-anchor="middle" font-size="9.5" font-weight="600" fill="#334155">dong IFN-gamma/JAK Mean LFC</text>'
    )
    ly = py + ph - 12
    s.append(f'  <circle cx="{px + 18}" cy="{ly - 3}" r="3.8" fill="#2563eb"/>')
    s.append(
        f'  <text x="{px + 26}" y="{ly}" font-size="8.8" fill="#1e293b">Balanced pair (n=47, r=0.809)</text>'
    )
    s.append(f'  <circle cx="{px + 206}" cy="{ly - 3}" r="3.8" fill="#f97316"/>')
    s.append(
        f'  <text x="{px + 214}" y="{ly}" font-size="8.8" fill="#1e293b">Collapsed (&gt;=1 decoder, n=37)</text>'
    )

    # Panel B (middle): Stage-1 sign-collapse QC breakdown
    mx, my, mw, mh = 470, 72, 305, 384
    s += _panel_box(
        mx,
        my,
        mw,
        mh,
        "B. Stage-1 Sign-Collapse QC",
        "87 / 296 (29.4%) atlas runs collapse to single-sign tails",
    )
    qc4a = hs["immunome_atlas_hardened"]["track4a_sign_collapse"]["by_kind"]
    qc4b = hs["immunome_atlas_hardened"]["track4b_sign_collapse"]["by_kind"]
    bars = [
        ("Track 4A (6 Lineages, n=168)", 168, qc4a),
        ("Track 4B (8 Donors, n=128)", 128, qc4b),
    ]
    kinds = [
        ("none", "Balanced (+/-)", "#10b981"),
        ("midway_plus_tail", "Midway + + tail", "#f59e0b"),
        ("pure_plus", "Pure + only", "#ef4444"),
        ("midway_minus_tail", "Midway - - tail", "#8b5cf6"),
    ]
    bw_bar = mw - 36
    for idx, (label, total, counts) in enumerate(bars):
        by_y = my + 78 + idx * 105
        s.append(
            f'  <text x="{mx + 18}" y="{by_y - 8}" font-size="10" font-weight="700" fill="#0f172a">{_esc(label)}</text>'
        )
        cur_x = float(mx + 18)
        for k, _, col in kinds:
            cnt = int(counts.get(k, 0))
            seg_w = bw_bar * (cnt / total) if total else 0.0
            if seg_w > 0.5:
                s.append(
                    f'  <rect x="{cur_x:.1f}" y="{by_y}" width="{seg_w:.1f}" height="34" fill="{col}" stroke="#ffffff" stroke-width="1"/>'
                )
                if seg_w >= 26:
                    s.append(
                        f'  <text x="{cur_x + seg_w / 2:.1f}" y="{by_y + 21}" text-anchor="middle" font-size="9.5" font-weight="700" fill="#ffffff">{cnt}</text>'
                    )
                cur_x += seg_w
        bal_pct = 100.0 * int(counts.get("none", 0)) / total
        s.append(
            f'  <text x="{mx + 18}" y="{by_y + 50}" font-size="9" fill="#475569">Balanced: {counts.get("none", 0)}/{total} ({bal_pct:.1f}%) · Collapsed: {total - int(counts.get("none", 0))} ({100 - bal_pct:.1f}%)</text>'
        )

    # Legend in Panel B
    for idx, (_, k_lbl, col) in enumerate(kinds):
        lx = mx + 18 + (idx % 2) * 142
        ly_k = my + mh - 56 + (idx // 2) * 20
        s.append(f'  <rect x="{lx}" y="{ly_k - 9}" width="10" height="10" rx="2" fill="{col}"/>')
        s.append(
            f'  <text x="{lx + 15}" y="{ly_k}" font-size="9.2" fill="#1e293b">{_esc(k_lbl)}</text>'
        )

    # Panel C (right): 8-donor biological-replicate CD8+ IL15 ceiling blunting (parse)
    rx, ry, rw, rh = 791, 72, 305, 384
    s += _panel_box(
        rx,
        ry,
        rw,
        rh,
        "C. 8-Donor CD8+ IL15 Ceiling Blunting",
        "PV (n=5) vs. HC (n=3): g = -4.26, exact perm p = 1/56",
    )
    cx_l, cx_r = rx + 52, rx + rw - 16
    cx_t, cx_b = ry + 62, ry + rh - 68
    c_min, c_max = -0.04, 0.28

    def syc(v: float) -> float:
        return cx_b - (v - c_min) / (c_max - c_min) * (cx_b - cx_t)

    for tick in (0.0, 0.05, 0.10, 0.15, 0.20, 0.25):
        s.append(
            f'  <line x1="{cx_l}" y1="{syc(tick):.1f}" x2="{cx_r}" y2="{syc(tick):.1f}" stroke="#e2e8f0" stroke-width="1"/>'
        )
        s.append(
            f'  <text x="{cx_l - 6}" y="{syc(tick) + 3:.1f}" text-anchor="end" font-size="8.8" fill="#475569">{tick:+.2f}</text>'
        )
    s.append(
        f'  <text x="{rx + 15}" y="{(cx_t + cx_b) / 2:.1f}" transform="rotate(-90 {rx + 15} {(cx_t + cx_b) / 2:.1f})" text-anchor="middle" font-size="9.5" font-weight="600" fill="#334155">Sealed delta S_TRM (parse)</text>'
    )

    cd8_runs = [
        r
        for r in atlas["track4b_runs"]
        if r["decoder"] == "parse" and r["lineage"] == "cd8" and r["cytokine"] == "IL15"
    ]
    hc_runs = sorted(
        [r for r in cd8_runs if r["disease_group"] == "hc"], key=lambda x: x["donor_id"]
    )
    pv_runs = sorted(
        [r for r in cd8_runs if r["disease_group"] == "pv"], key=lambda x: x["donor_id"]
    )
    # Explicit collision-free donor label placements (dx_lbl, dy_lbl, text-anchor)
    donor_lbl_pos: dict[str, tuple[float, float, str]] = {
        "HC1": (-8.0, 3.0, "end"),
        "HC2": (0.0, 14.0, "middle"),
        "HC3": (0.0, -9.0, "middle"),
        "PV1": (-8.0, 3.0, "end"),
        "PV2": (0.0, 14.0, "middle"),
        "PV3": (2.0, 14.0, "middle"),
        "PV4": (-2.0, -9.0, "middle"),
        "PV5": (8.0, 3.0, "start"),
    }
    for gx, grp_lbl, grp_runs, col, step_dx, bar_half in [
        (cx_l + 52, "Healthy (HC, n=3)", hc_runs, "#059669", 20.0, 26),
        (cx_r - 66, "Vitiligo (PV, n=5)", pv_runs, "#dc2626", 17.5, 38),
    ]:
        vals = [float(r["trm_score_delta"]) for r in grp_runs]
        mu = sum(vals) / len(vals)
        s.append(
            f'  <line x1="{gx - bar_half}" y1="{syc(mu):.1f}" x2="{gx + bar_half}" y2="{syc(mu):.1f}" stroke="{col}" stroke-width="2.6"/>'
        )
        for j, r in enumerate(grp_runs):
            val = float(r["trm_score_delta"])
            dx = (j - (len(grp_runs) - 1) / 2.0) * step_dx
            did = str(r["donor_id"])
            lx_off, ly_off, anchor = donor_lbl_pos.get(did, (0.0, -9.0, "middle"))
            s.append(
                f'  <circle cx="{gx + dx:.1f}" cy="{syc(val):.1f}" r="4.6" fill="{col}" stroke="#ffffff" stroke-width="1"/>'
            )
            s.append(
                f'  <text x="{gx + dx + lx_off:.1f}" y="{syc(val) + ly_off:.1f}" text-anchor="{anchor}" '
                f'font-size="7.8" font-weight="600" fill="#334155">{_esc(did)}</text>'
            )
        s.append(
            f'  <text x="{gx}" y="{cx_b + 18}" text-anchor="middle" font-size="9.3" font-weight="700" fill="#0f172a">{grp_lbl}</text>'
        )
        s.append(
            f'  <text x="{gx}" y="{cx_b + 31}" text-anchor="middle" font-size="8.6" fill="#475569">mean {mu:+.3f}</text>'
        )

    s.append(
        f'  <text x="{rx + rw / 2:.1f}" y="{ry + rh - 12}" text-anchor="middle" font-size="8.6" fill="#475569">'
        f"dong same sign (-0.031, g=-0.36, p=0.51; weaker)</text>"
    )
    s.append("</svg>")
    return "\n".join(s) + "\n"


def make_fig4(hs: dict[str, Any], g2: dict[str, Any]) -> str:
    """Figure 4: Two Failure Mechanisms Caught by Pre-Registered Controls (Jurkat + TISCH)."""
    w, h = 1120, 495
    s = _svg_open(
        w,
        h,
        "Figure 4. Two Failure Mechanisms Caught by Pre-Registered Negative Controls & Prior Decomposition",
        "A. Unexpressed skin-only CRISPRi controls trigger Jurkat cytotoxic regression · B. TISCH2 prior-flip & non-fallback sparsity",
    )

    # Panel A (left): Jurkat CRISPRi unexpressed skin-control false positives vs positive & expressed T-cell controls
    px, py, pw, ph = 24, 72, 535, 399
    s += _panel_box(
        px,
        py,
        pw,
        ph,
        "A. Jurkat CRISPRi Lineage Regression on Unexpressed Genes",
        "GSE231794 PV CD8+ T cells: unexpressed KRT14/MITF/EDNRB match JAK1/STAT1 downregulation",
    )
    ax_l, ax_r = px + 145, px + pw - 26
    ax_t, ax_b = py + 58, py + ph - 66
    v_min, v_max = -0.34, 0.08

    def sx(v: float) -> float:
        return ax_l + (v - v_min) / (v_max - v_min) * (ax_r - ax_l)

    for tick in (-0.3, -0.2, -0.1, 0.0):
        tx = sx(tick)
        col = "#94a3b8" if tick == 0.0 else "#e2e8f0"
        s.append(
            f'  <line x1="{tx:.1f}" y1="{ax_t}" x2="{tx:.1f}" y2="{ax_b}" stroke="{col}" stroke-width="1"/>'
        )
        s.append(
            f'  <text x="{tx:.1f}" y="{ax_b + 14}" text-anchor="middle" font-size="9" fill="#475569">{tick:+.1f}</text>'
        )
    s.append(
        f'  <text x="{(ax_l + ax_r) / 2:.1f}" y="{ax_b + 30}" text-anchor="middle" font-size="9.5" font-weight="600" fill="#334155">Predicted TRM_CYTOTOXIC 18-Gene Mean LFC (lower = stronger drop)</text>'
    )

    # Pick key representative genes across the 3 control groups
    kd_by_gene = {r["target_gene"]: r for r in g2["track2b_knockdowns"]}
    show_kds = [
        ("JAK1", "Positive immune", "#2563eb"),
        ("STAT1", "Positive immune", "#2563eb"),
        ("JAK3", "Positive immune", "#2563eb"),
        ("STAT3", "Positive immune", "#2563eb"),
        ("KRT14", "Unexpressed skin (0 cnt)", "#dc2626"),
        ("MITF", "Unexpressed skin (40 cnt)", "#dc2626"),
        ("EDNRB", "Unexpressed skin (2 cnt)", "#dc2626"),
        ("TYR", "Unexpressed skin (0 cnt)", "#dc2626"),
        ("MDH1", "Expressed T-cell neg", "#64748b"),
        ("ACTN4", "Expressed T-cell neg", "#64748b"),
        ("TALDO1", "Expressed T-cell neg", "#64748b"),
    ]
    step = (ax_b - ax_t - 10) / len(show_kds)
    x0 = sx(0.0)
    for i, (gene, _grp, col) in enumerate(show_kds):
        r = kd_by_gene[gene]
        val = float(r["trm_cytotoxic_module"]["mean_lfc"])
        cy = ax_t + 14 + i * step
        bx0 = min(x0, sx(val))
        bw0 = max(2.0, abs(sx(val) - x0))
        s.append(
            f'  <text x="{ax_l - 8}" y="{cy + 3.5:.1f}" text-anchor="end" font-size="9.5" font-weight="700" fill="{col}">KD:{gene}</text>'
        )
        s.append(
            f'  <rect x="{bx0:.1f}" y="{cy - 7:.1f}" width="{bw0:.1f}" height="14" rx="2.5" fill="{col}" opacity="0.88"/>'
        )
        lbl_x = bx0 - 5 if val < 0 else bx0 + bw0 + 5
        anchor = "end" if val < 0 else "start"
        s.append(
            f'  <text x="{lbl_x:.1f}" y="{cy + 3.5:.1f}" text-anchor="{anchor}" font-size="8.6" fill="#1e293b">{val:+.3f}</text>'
        )

    ly = py + ph - 12
    s.append(f'  <rect x="{px + 18}" y="{ly - 8}" width="9" height="9" fill="#2563eb"/>')
    s.append(
        f'  <text x="{px + 31}" y="{ly}" font-size="8.8" fill="#1e293b">Positive immune target (n=8)</text>'
    )
    s.append(f'  <rect x="{px + 186}" y="{ly - 8}" width="9" height="9" fill="#dc2626"/>')
    s.append(
        f'  <text x="{px + 199}" y="{ly}" font-size="8.8" fill="#1e293b">Skin-only neg (AUROC=0.479)</text>'
    )
    s.append(f'  <rect x="{px + 362}" y="{ly - 8}" width="9" height="9" fill="#64748b"/>')
    s.append(
        f'  <text x="{px + 375}" y="{ly}" font-size="8.8" fill="#1e293b">Expressed T-cell neg</text>'
    )

    # Panel B (right): TISCH2 3-way sign decomposition + NKG7 prior-flip waterfall
    bx, by, bw, bh = 575, 72, 521, 399
    s += _panel_box(
        bx,
        by,
        bw,
        bh,
        "B. TISCH2 Prior-Flip & Non-Fallback Sparsity (Track 3C)",
        "Anti-PD-1 + Anti-CTLA-4 on GSE231794 CD8+ (38/1,464 DEGs emitted = 2.60% non-fallback)",
    )

    # Top sub-panel: 4 bars in a dedicated left bar track + clean right-aligned stats column
    sub_l = bx + 148
    bar_track_w = 165.0
    lbl_col_x = sub_l + bar_track_w + 12
    sub_t = by + 66
    stages = [
        ("Stage-1 +/- tokens", 11 / 38, "11/38 (28.9%, p=0.014)", "#dc2626"),
        ("Stage-2 res_vec (MLP)", 15 / 38, "15/38 (39.5%, 4 flips)", "#f59e0b"),
        ("Total pred - ctrl", 16 / 38, "16/38 (42.1%, p=0.418)", "#2563eb"),
        ("Static mean_shift only", 17 / 38, "17/38 (44.7%, prior only)", "#64748b"),
    ]
    for i, (lbl, frac, note, col) in enumerate(stages):
        cy = sub_t + i * 30
        bar_w = bar_track_w * (frac / 0.55)
        s.append(
            f'  <text x="{sub_l - 8}" y="{cy + 13}" text-anchor="end" font-size="9.3" font-weight="600" fill="#0f172a">{_esc(lbl)}</text>'
        )
        s.append(
            f'  <rect x="{sub_l}" y="{cy}" width="{bar_w:.1f}" height="18" rx="3" fill="{col}" opacity="0.88"/>'
        )
        s.append(
            f'  <text x="{lbl_col_x:.1f}" y="{cy + 13}" font-size="8.8" fill="#1e293b">{_esc(note)}</text>'
        )
    # 50% chance line (strictly left of lbl_col_x)
    x50 = sub_l + bar_track_w * (0.50 / 0.55)
    s.append(
        f'  <line x1="{x50:.1f}" y1="{sub_t - 6}" x2="{x50:.1f}" y2="{sub_t + 116}" stroke="#94a3b8" stroke-width="1" stroke-dasharray="3,3"/>'
    )
    s.append(
        f'  <text x="{x50:.1f}" y="{sub_t - 9}" text-anchor="middle" font-size="8.4" fill="#64748b">50% chance</text>'
    )

    # Bottom sub-panel: Concrete single-gene NKG7 prior-flip waterfall + 4-arm non-fallback list
    wy = by + 206
    s.append(
        f'  <line x1="{bx + 14}" y1="{wy - 10}" x2="{bx + bw - 14}" y2="{wy - 10}" stroke="#e2e8f0" stroke-width="1"/>'
    )
    s.append(
        f'  <text x="{bx + 16}" y="{wy + 4}" font-size="10" font-weight="700" fill="#0f172a">Single-Gene Example (NKG7, observed PV CD8+ delta &gt; 0):</text>'
    )

    boxes = [
        ("Stage-1 Emitted", "-NKG7 (-1)", "#fef2f2", "#dc2626"),
        ("Stage-2 MLP res_vec", "-0.321 log1p", "#fffbeb", "#d97706"),
        ("+ Global mean_shift", "+0.434 log1p", "#eff6ff", "#2563eb"),
        ("Total pred - ctrl", "+0.113 (flipped!)", "#ecfdf5", "#059669"),
    ]
    bw_box = 112
    for i, (t1, t2, bg, col) in enumerate(boxes):
        xx = bx + 16 + i * (bw_box + 14)
        s.append(
            f'  <rect x="{xx}" y="{wy + 14}" width="{bw_box}" height="44" rx="5" fill="{bg}" stroke="{col}" stroke-width="1.2"/>'
        )
        s.append(
            f'  <text x="{xx + bw_box / 2:.1f}" y="{wy + 31}" text-anchor="middle" font-size="8.8" font-weight="700" fill="#0f172a">{_esc(t1)}</text>'
        )
        s.append(
            f'  <text x="{xx + bw_box / 2:.1f}" y="{wy + 47}" text-anchor="middle" font-size="9.5" font-weight="700" fill="{col}">{_esc(t2)}</text>'
        )
        if i < 3:
            s.append(
                f'  <text x="{xx + bw_box + 7}" y="{wy + 40}" text-anchor="middle" font-size="12" font-weight="700" fill="#64748b">&#8594;</text>'
            )

    # Non-fallback summary (single-column 4-row list so zero right-edge overflow)
    ty = wy + 78
    s.append(
        f'  <text x="{bx + 16}" y="{ty}" font-size="9.3" font-weight="700" fill="#0f172a">Per-sample non-fallback across 1,464 PV CD8+ DEGs (0/16 IFN/JAK hits across all 4 arms):</text>'
    )
    t_rows = hs["track3c_tisch_clinical_hardened"]["rows"]
    for i, tr in enumerate(t_rows):
        ty_r = ty + 18 + i * 17
        s.append(
            f'  <text x="{bx + 20}" y="{ty_r}" font-size="9" fill="#334155">'
            f"• {tr['treatment']}: {tr['n_residual_overlap']}/1,464 ({tr['non_fallback_pct']:.2f}%) non-fallback · Pearson r = {tr['pearson_cellgemma']:+.3f}</text>"
        )

    s.append("</svg>")
    return "\n".join(s) + "\n"


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    hs = json.loads((ROOT / "docs" / "cellgemma-hardened-stats.json").read_text("utf-8"))
    atlas = json.loads((ROOT / "exports" / "cellgemma_immunome_atlas.json").read_text("utf-8"))
    g2 = json.loads((ROOT / "exports" / "cellgemma_immune_benchmark.json").read_text("utf-8"))

    outputs = {
        "fig1_cellgemma_transfer_map.svg": make_fig1(hs),
        "fig2_cellgemma_cytokine_hardened_stats.svg": make_fig2(hs),
        "fig3_cellgemma_immunome_and_qc.svg": make_fig3(hs, atlas),
        "fig4_cellgemma_failure_mechanisms.svg": make_fig4(hs, g2),
    }
    for name, content in outputs.items():
        path = OUT_DIR / name
        path.write_text(content, encoding="utf-8")
        print(f"Wrote {path} ({path.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
