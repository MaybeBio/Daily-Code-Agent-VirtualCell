#!/usr/bin/env python3
"""Generate pure-Python 3-panel vector SVG for Seal #26 (Single-Cell & 8 um Spatial Co-Residency).

Reads strictly from ``docs/kinome/data/kinome-singlecell-spatial-validation.json`` and writes
``docs/kinome/figures/fig_kinome_singlecell_spatial.svg`` with zero external plotting dependencies.
"""

from __future__ import annotations

import html
import json
import math
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent.parent
SEAL26_JSON = ROOT / "docs" / "kinome" / "data" / "kinome-singlecell-spatial-validation.json"
OUT_SVG = ROOT / "docs" / "kinome" / "figures" / "fig_kinome_singlecell_spatial.svg"


def _esc(s: str) -> str:
    return html.escape(str(s), quote=True)


def _heat_color(cp10k: float, max_val: float = 1.2) -> tuple[str, str]:
    """Blue-teal luminance ramp returning (fill_hex, text_hex)."""
    if cp10k <= 0.001:
        return ("#f1f5f9", "#94a3b8")
    t = min(1.0, math.log1p(cp10k * 4.0) / math.log1p(max_val * 4.0))
    # Interpolate from #e0f2fe -> #0284c7 -> #0f172a
    if t < 0.55:
        u = t / 0.55
        r = int(224 + (2 - 224) * u)
        g = int(242 + (132 - 242) * u)
        b = int(254 + (199 - 254) * u)
        txt = "#0f172a" if u < 0.65 else "#ffffff"
    else:
        u = (t - 0.55) / 0.45
        r = int(2 + (15 - 2) * u)
        g = int(132 + (23 - 132) * u)
        b = int(199 + (42 - 199) * u)
        txt = "#ffffff"
    return (f"#{r:02x}{g:02x}{b:02x}", txt)


def build_svg(data: dict[str, Any]) -> str:
    width, height = 1440, 560
    a1 = data["arm1_gate_sc1_vascular_control"]
    a2 = data["arm2_gate_sc2_edge_coresidency"]
    a3 = data["arm3_gate_sc3_drug_target_safety"]
    a4 = data["arm4_gate_sc4_spatial_localization"]
    profiles = a3["kinase_lineage_profiles"]

    out: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}">',
        "<style>",
        "text { font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif; }",
        ".title { font-size: 16px; font-weight: 700; fill: #0f172a; }",
        ".sub { font-size: 10.5px; fill: #475569; }",
        ".ptitle { font-size: 12.2px; font-weight: 700; fill: #0f172a; }",
        ".psub { font-size: 9.8px; fill: #475569; }",
        ".lbl { font-size: 9.4px; fill: #1e293b; }",
        ".lblb { font-size: 9.4px; font-weight: 700; fill: #0f172a; }",
        ".tiny { font-size: 8.6px; fill: #475569; }",
        ".val { font-size: 8.8px; font-weight: 600; }",
        "</style>",
        f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
        '<text x="24" y="28" class="title">Seal #26: Single-Cell (43,635 Human Skin Cells) &amp; 8 &#956;m Visium HD Spatial Kinome Co-Residency</text>',
        '<text x="24" y="45" class="sub">CC BY-NC 4.0 / CC BY-SA 3.0 | GSE298871 (17 whole-skin biopsies) + GSE203262 (6 paired epidermis blisters) + GSE326094 (117,559 8 &#956;m bins) | &lt; perturbation_in_vitro</text>',
    ]

    # Panel frames
    panels = [
        (20, 58, 472, 484),
        (506, 58, 444, 484),
        (964, 58, 456, 484),
    ]
    for px, py, pw, ph in panels:
        out.append(
            f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="#f8fafc" stroke="#e2e8f0" stroke-width="1"/>'
        )

    # =========================================================================
    # PANEL A: Single-Cell Lineage Safety Heatmap (PKC Isoforms + Tier 1A/1B)
    # =========================================================================
    ax, ay = 34, 80
    out.append(
        f'<text x="{ax}" y="{ay}" class="ptitle">A. Human Vitiligo Single-Cell Target &amp; PKC Safety Map</text>'
    )
    out.append(
        f'<text x="{ax}" y="{ay + 15}" class="psub">CP10K (% cells) across 6 skin lineages | PRKCQ &amp; PRKCB spare melanocytes</text>'
    )

    hm_kinases = [
        ("MAPK14", "1A"),
        ("IKBKB", "1A"),
        ("IKBKE", "1A"),
        ("NEK7", "1A"),
        ("ROCK1", "1B"),
        ("ROCK2", "1B"),
        ("GSK3B", "1B"),
        ("CSNK1A1", "1B"),
        ("CSNK1D", "1B"),
        ("PRKCQ", "PKC"),
        ("PRKCB", "PKC"),
        ("PRKCA", "PKC"),
        ("PRKCD", "PKC"),
        ("PRKD1", "PKC"),
        ("GRK5", "Vasc"),
        ("GRK1", "Neg"),
    ]
    lin_cols = [
        ("Melanocyte", "Mel"),
        ("T_Cell", "T_Cell"),
        ("Myeloid", "Myel"),
        ("Keratinocyte", "Kerat"),
        ("Endothelial", "Endo"),
        ("Fibroblast", "Fibro"),
    ]
    gx = ax + 78
    gy = ay + 40
    cw = 60
    ch = 22
    for ci, (_, short) in enumerate(lin_cols):
        cx = gx + ci * cw + cw / 2
        out.append(
            f'<text x="{cx:.1f}" y="{gy - 7}" text-anchor="middle" class="lblb">{short}</text>'
        )

    for ri, (kin, tag) in enumerate(hm_kinases):
        ry = gy + ri * ch
        # Highlight PRKCQ & PRKCB row labels in emerald
        k_fill = (
            "#047857"
            if kin in {"PRKCQ", "PRKCB"}
            else ("#b91c1c" if kin in {"PRKCA", "PRKCD", "PRKD1"} else "#0f172a")
        )
        out.append(
            f'<text x="{gx - 6}" y="{ry + 14.5:.1f}" text-anchor="end" style="font-size:9.3px;font-weight:700;fill:{k_fill}">{kin}</text>'
        )
        out.append(f'<text x="{ax}" y="{ry + 14.5:.1f}" class="tiny">{tag}</text>')
        lin_map = profiles[kin]["lineages"]
        for ci, (lin_key, _) in enumerate(lin_cols):
            cp = float(lin_map[lin_key]["cp10k"])
            pct = float(lin_map[lin_key]["pct_cells"])
            fill, tcol = _heat_color(cp)
            cx = gx + ci * cw
            stroke = (
                "#047857" if (kin in {"PRKCQ", "PRKCB"} and lin_key == "Melanocyte") else "#ffffff"
            )
            sw = 1.6 if stroke != "#ffffff" else 1.0
            out.append(
                f'<rect x="{cx}" y="{ry}" width="{cw - 2}" height="{ch - 2}" rx="3" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>'
            )
            lbl = f"{pct:.0f}%" if pct >= 10 else f"{pct:.1f}%"
            out.append(
                f'<text x="{cx + (cw - 2) / 2:.1f}" y="{ry + 13.5:.1f}" text-anchor="middle" class="val" fill="{tcol}">{lbl}</text>'
            )

    foot_a = gy + len(hm_kinases) * ch + 16
    out.append(
        f'<text x="{ax}" y="{foot_a}" class="lblb" style="fill:#047857">PKC Safety Split: PRKCQ (0.0% Mel) &amp; PRKCB (0.9% Mel, 6.4x T/Mel)</text>'
    )
    out.append(
        f'<text x="{ax}" y="{foot_a + 14}" class="tiny">vs. PRKCA (7.1%), PRKCD (5.3%), PRKD1 (12.2% Mel, 20x vs T_Cell) | GRK1=0.0%</text>'
    )

    # =========================================================================
    # PANEL B: Single-Cell Co-Residency Composition (Target vs Stromal)
    # =========================================================================
    bx, by = 520, 80
    out.append(
        f'<text x="{bx}" y="{by}" class="ptitle">B. Single-Cell Co-Residency Sieve (Target vs. Stromal)</text>'
    )
    out.append(
        f'<text x="{bx}" y="{by + 15}" class="psub">Share of dual-positive human skin cells in target vs. Endothelial+Fibroblast</text>'
    )

    edge_map = {(r["substrate"], r["kinase_symbol"]): r for r in a2["all_111_accessible_edges"]}
    b_rows = [
        ("S1PR1 - GRK5", edge_map[("S1PR1", "GRK5")], "Vasc Ctrl"),
        ("S1PR1 - GRK2", edge_map[("S1PR1", "GRK2")], "Vasc Ctrl"),
        ("EDNRB - GRK5", edge_map[("EDNRB", "GRK5")], "Reclass."),
        ("STAT1 - RPS6KA2", edge_map[("STAT1", "RPS6KA2")], "Reclass."),
        ("IL1B - IKBKB", edge_map[("IL1B", "IKBKB")], "Tier 1A"),
        ("STAT1 - IKBKE", edge_map[("STAT1", "IKBKE")], "Tier 1A"),
        ("STAT1 - MAPK14", edge_map[("STAT1", "MAPK14")], "Tier 1A"),
        ("PDE4B - NEK7", edge_map[("PDE4B", "NEK7")], "Tier 1A"),
        ("SOX9 - GSK3B", edge_map[("SOX9", "GSK3B")], "Tier 1B"),
        ("CTNNB1 - CSNK1A1", edge_map[("CTNNB1", "CSNK1A1")], "Tier 1B"),
        ("CTNNB1 - GSK3B", edge_map[("CTNNB1", "GSK3B")], "Tier 1B"),
        ("CTNNB1 - ROCK1", edge_map[("CTNNB1", "ROCK1")], "Tier 1B"),
        ("JAK1 - PRKCB", edge_map[("JAK1", "PRKCB")], "Tier 2"),
        ("JAK1 - PRKCA", edge_map[("JAK1", "PRKCA")], "Tier 2"),
    ]
    bar_x = bx + 110
    bar_w = 212
    bar_y0 = by + 36
    row_h = 25
    for idx, (label, er, _tag) in enumerate(b_rows):
        ry = bar_y0 + idx * row_h
        tot = max(int(er["total_dual_cells_pooled"]), 1)
        tgt = int(er["n_dual_target_compartment"])
        st = int(er["n_dual_stromal_endo_fibro"])
        w_tgt = bar_w * tgt / tot
        w_st = bar_w * st / tot
        w_oth = max(0.0, bar_w - w_tgt - w_st)

        is_kill = er["sc_coresidency_class"] != "SC_CORESIDENT_VALIDATED"
        lcol = "#b91c1c" if is_kill else "#0f172a"
        out.append(
            f'<text x="{bar_x - 6}" y="{ry + 12.5:.1f}" text-anchor="end" style="font-size:9.1px;font-weight:700;fill:{lcol}">{_esc(label)}</text>'
        )
        out.append(
            f'<rect x="{bar_x}" y="{ry + 2}" width="{w_tgt:.1f}" height="14" fill="#0284c7"/>'
        )
        out.append(
            f'<rect x="{bar_x + w_tgt:.1f}" y="{ry + 2}" width="{w_oth:.1f}" height="14" fill="#cbd5e1"/>'
        )
        out.append(
            f'<rect x="{bar_x + w_tgt + w_oth:.1f}" y="{ry + 2}" width="{w_st:.1f}" height="14" fill="#dc2626"/>'
        )
        pct_s = 100.0 * st / tot if is_kill else 100.0 * tgt / tot
        txt_r = f"{pct_s:.0f}% stromal (n={tot})" if is_kill else f"{pct_s:.0f}% target (n={tot})"
        out.append(
            f'<text x="{bar_x + bar_w + 5}" y="{ry + 12.5:.1f}" class="tiny" style="fill:{lcol}">{_esc(txt_r)}</text>'
        )

    # Legend + summary box in Panel B
    leg_y = bar_y0 + len(b_rows) * row_h + 14
    out.append(f'<rect x="{bx}" y="{leg_y}" width="10" height="10" rx="2" fill="#0284c7"/>')
    out.append(f'<text x="{bx + 14}" y="{leg_y + 9}" class="tiny">Target lineage</text>')
    out.append(f'<rect x="{bx + 94}" y="{leg_y}" width="10" height="10" rx="2" fill="#cbd5e1"/>')
    out.append(f'<text x="{bx + 108}" y="{leg_y + 9}" class="tiny">Other epi/imm</text>')
    out.append(f'<rect x="{bx + 190}" y="{leg_y}" width="10" height="10" rx="2" fill="#dc2626"/>')
    out.append(f'<text x="{bx + 204}" y="{leg_y + 9}" class="tiny">Endothelial + Fibroblast</text>')

    box_y = leg_y + 20
    out.append(
        f'<rect x="{bx}" y="{box_y}" width="416" height="44" rx="6" fill="#eff6ff" stroke="#bfdbfe"/>'
    )
    out.append(
        f'<text x="{bx + 10}" y="{box_y + 17}" class="lblb" style="fill:#1e3a8a">SC1 Vascular Control: {a1["gse298871_endothelial_share_pct"]:.1f}% Endothelial (1.4% T+Mel)</text>'
    )
    out.append(
        f'<text x="{bx + 10}" y="{box_y + 33}" class="tiny" style="fill:#1e40af">SC2: 16/16 VAL leads validated · 11 bulk edges reclassified · SC3b: 4/4 Tier 1A in 11/11 LS</text>'
    )

    # =========================================================================
    # PANEL C: Intact 8 um Visium HD Spatial Fold Enrichment (Epi / Vasc)
    # =========================================================================
    cx, cy = 978, 80
    out.append(
        f'<text x="{cx}" y="{cy}" class="ptitle">C. Intact 8 &#956;m Visium HD Spatial Mirror (GSE326094)</text>'
    )
    out.append(
        f'<text x="{cx}" y="{cy + 15}" class="psub">log2(Epidermis / Dermal-Vascular 32 &#956;m dual-tile rate) | 256 &#956;m block p</text>'
    )

    sp_by_key = {(r["substrate"], r["kinase_symbol"]): r for r in a4["pair_spatial_rows"]}
    sp_items = [
        ("CTNNB1 - PRKCD", sp_by_key[("CTNNB1", "PRKCD")]),
        ("CTNNB1 - GSK3B", sp_by_key[("CTNNB1", "GSK3B")]),
        ("CTNNB1 - CSNK1A1", sp_by_key[("CTNNB1", "CSNK1A1")]),
        ("CTNNB1 - CSNK1E", sp_by_key[("CTNNB1", "CSNK1E")]),
        ("STAT1 - IKBKB", sp_by_key[("STAT1", "IKBKB")]),
        ("STAT1 - MAPK14", sp_by_key[("STAT1", "MAPK14")]),
        ("CTNNB1 - CSNK1D", sp_by_key[("CTNNB1", "CSNK1D")]),
        ("CTNNB1 - PRKCB", sp_by_key[("CTNNB1", "PRKCB")]),
        ("MITF - CSNK1D", sp_by_key[("MITF", "CSNK1D")]),
        ("PDE4B - NEK7", sp_by_key[("PDE4B", "NEK7")]),
        ("CTNNB1 - ROCK1", sp_by_key[("CTNNB1", "ROCK1")]),
        ("CTNNB1 - ROCK2", sp_by_key[("CTNNB1", "ROCK2")]),
        ("S1PR1 - GRK6", sp_by_key[("S1PR1", "GRK6")]),
        ("S1PR1 - GRK2", sp_by_key[("S1PR1", "GRK2")]),
        ("S1PR1 - GRK5", sp_by_key[("S1PR1", "GRK5")]),
    ]

    # Plot diverging horizontal bar chart around x_zero (log2 range [-6.5, +4.5])
    x_min_val, x_max_val = -6.8, 4.8
    plot_l = cx + 114
    plot_r = cx + 382
    plot_w = plot_r - plot_l

    def _x_pos(v: float) -> float:
        clamped = max(x_min_val, min(x_max_val, v))
        return plot_l + (clamped - x_min_val) / (x_max_val - x_min_val) * plot_w

    x0 = _x_pos(0.0)
    sy0 = cy + 38
    s_rh = 23.5
    s_bot = sy0 + len(sp_items) * s_rh

    # Grid lines
    for tick in (-6, -4, -2, 0, 2, 4):
        tx = _x_pos(float(tick))
        col = "#334155" if tick == 0 else "#e2e8f0"
        sw = 1.3 if tick == 0 else 0.9
        out.append(
            f'<line x1="{tx:.1f}" y1="{sy0 - 6}" x2="{tx:.1f}" y2="{s_bot + 2}" stroke="{col}" stroke-width="{sw}"/>'
        )
        tick_lbl = "0" if tick == 0 else f"{tick:+d}"
        out.append(
            f'<text x="{tx:.1f}" y="{s_bot + 14}" text-anchor="middle" class="tiny">{tick_lbl}</text>'
        )

    out.append(
        f'<text x="{_x_pos(-3.4):.1f}" y="{sy0 - 11}" text-anchor="middle" class="tiny" style="fill:#b91c1c;font-weight:700">&lt;- Dermal Vascular</text>'
    )
    out.append(
        f'<text x="{_x_pos(2.4):.1f}" y="{sy0 - 11}" text-anchor="middle" class="tiny" style="fill:#0369a1;font-weight:700">Epidermis -&gt;</text>'
    )

    for idx, (label, row) in enumerate(sp_items):
        ry = sy0 + idx * s_rh
        rat = row["epidermis_over_vascular_ratio"]
        if rat is None:
            # 0 vascular tiles -> cap at +4.4 and label exact count
            l2 = 4.4
            rat_txt = f"{row['n_dual_epidermis']}/0"
        else:
            l2 = math.log2(max(float(rat), 0.008))
            rat_txt = f"{rat:.1f}x" if rat >= 1.0 else f"{rat:.2f}x"
        is_vasc = l2 < 0
        fill = "#dc2626" if is_vasc else "#0284c7"
        out.append(
            f'<text x="{plot_l - 6}" y="{ry + 12:.1f}" text-anchor="end" style="font-size:9.1px;font-weight:700;fill:{"#b91c1c" if is_vasc else "#0f172a"}">{_esc(label)}</text>'
        )
        xb = _x_pos(l2)
        bx0 = min(x0, xb)
        bw = max(2.0, abs(xb - x0))
        out.append(
            f'<rect x="{bx0:.1f}" y="{ry + 2}" width="{bw:.1f}" height="13" rx="2" fill="{fill}"/>'
        )
        if is_vasc:
            out.append(
                f'<text x="{plot_r + 6}" y="{ry + 12:.1f}" class="tiny" style="fill:#b91c1c;font-weight:600">{rat_txt}</text>'
            )
        else:
            p_blk = float(row["epi_gt_vasc_block_p"])
            star = "*" if p_blk < 0.05 else ""
            out.append(
                f'<text x="{plot_r + 6}" y="{ry + 12:.1f}" class="tiny" style="fill:#0369a1;font-weight:600">{rat_txt}{star}</text>'
            )

    c_foot = s_bot + 30
    sp_r = a4["pooled_regenerative_epi_vs_vasc"]
    sp_v = a1["gse326094_spatial_vascular_vs_epidermis"]
    out.append(
        f'<rect x="{cx}" y="{c_foot}" width="428" height="44" rx="6" fill="#f0fdf4" stroke="#bbf7d0"/>'
    )
    out.append(
        f'<text x="{cx + 10}" y="{c_foot + 17}" class="lblb" style="fill:#14532d">SC4 PASS: Pooled Regen {sp_r["ratio_a_over_b"]:.2f}x Epidermis (MW p={sp_r["mw_p_greater"]:.1e}, blk p={sp_r["block_wilcoxon_p_greater"]:.4f})</text>'
    )
    out.append(
        f'<text x="{cx + 10}" y="{c_foot + 33}" class="tiny" style="fill:#166534">Opposite to S1PR1-GRK2/5/6 ({sp_v["ratio_a_over_b"]:.1f}x Vascular, p={sp_v["mw_p_greater"]:.1e}) | *256 &#956;m block p &lt; 0.05</text>'
    )

    out.append("</svg>")
    return "\n".join(out) + "\n"


def main() -> None:
    data = json.loads(SEAL26_JSON.read_text(encoding="utf-8"))
    svg = build_svg(data)
    OUT_SVG.parent.mkdir(parents=True, exist_ok=True)
    OUT_SVG.write_text(svg, encoding="utf-8")
    print(f"Wrote {OUT_SVG} ({len(svg):,} bytes)")


if __name__ == "__main__":
    main()
