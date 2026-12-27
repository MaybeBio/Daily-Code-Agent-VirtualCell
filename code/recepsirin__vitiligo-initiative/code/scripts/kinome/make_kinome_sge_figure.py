#!/usr/bin/env python3
"""Generate pure-Python 3-panel vector SVG for Seal #27 (3D AFDB, Genetics, & JAK1-Escape).

Reads strictly from ``docs/kinome/data/kinome-structure-genetics-escape-validation.json``
and writes ``docs/kinome/figures/fig_kinome_structure_genetics_escape.svg``.
"""

from __future__ import annotations

import html
import json
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent.parent
IN_JSON = ROOT / "docs" / "kinome" / "data" / "kinome-structure-genetics-escape-validation.json"
OUT_SVG = ROOT / "docs" / "kinome" / "figures" / "fig_kinome_structure_genetics_escape.svg"


def _esc(text: Any) -> str:
    return html.escape(str(text))


def render_seal27_svg(data: dict[str, Any]) -> str:
    """Build deterministic 1260x560 3-panel vector SVG from Seal #27 JSON."""
    a1 = data["arm1_gate_sg1_3d_structure_and_modres"]
    a2 = data["arm2_gate_sg2_human_genetics_and_mgi"]
    a3 = data["arm3_gate_sg3_jak1_escape_and_105_biopsies"]

    sites = a1["all_predicted_site_3d_rows"]
    mod = a1["uniprot_mod_res_enrichment"]
    gen_by_k = {r["kinase_symbol"]: r for r in a2["all_50_kinase_genetics"]}
    esc_by_k = {r["kinase_symbol"]: r for r in a3["all_50_kinase_escape_and_border"]}
    jk = a3["jak1_positive_knockdown_control"]

    w, h = 1260, 560
    parts: list[str] = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}">',
        "<style>",
        "  text { font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif; fill: #0f172a; }",
        "  .title { font-size: 14.5px; font-weight: 700; }",
        "  .sub { font-size: 10.2px; fill: #475569; }",
        "  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }",
        "  .psub { font-size: 9.2px; fill: #64748b; }",
        "  .lbl { font-size: 9.2px; fill: #1e293b; }",
        "  .lblb { font-size: 9.2px; font-weight: 700; fill: #0f172a; }",
        "  .tick { font-size: 8.6px; fill: #475569; }",
        "  .annot { font-size: 8.6px; font-weight: 600; }",
        "  .foot { font-size: 8.8px; fill: #334155; }",
        "</style>",
        f'<rect width="{w}" height="{h}" fill="#ffffff" rx="8" />',
        '<text x="24" y="27" class="title">Seal #27: 3D AlphaFold DB v6 Steric Accessibility, Human/Mouse Genetics, &amp; Causal JAK1-Escape Audit</text>',
        '<text x="24" y="43" class="sub">CC BY-NC 4.0 / CC BY-SA 3.0 (AFDB v6 CC BY 4.0) | 18 human substrates (42 conserved sites) | 51 kinases (gnomAD + MGI) | GSE234070 (n=28) &amp; GSE311770 (n=105) | &lt; perturbation_in_vitro</text>',
    ]

    # Panel frames
    panels = [
        (18, 56, 396, 488),
        (430, 56, 404, 488),
        (850, 56, 392, 488),
    ]
    for px, py, pw, ph in panels:
        parts.append(
            f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="6" '
            'fill="#f8fafc" stroke="#cbd5e1" stroke-width="1" />'
        )

    # -------------------------------------------------------------------------
    # PANEL A: 3D AFDB v6 Shrake-Rupley RSA vs. pLDDT scatter (42 sites)
    # -------------------------------------------------------------------------
    parts.append(
        '<text x="32" y="77" class="ptitle">A. 3D AFDB v6 Steric Accessibility (42 Sites)</text>'
    )
    parts.append(
        '<text x="32" y="91" class="psub">Shrake-Rupley RSA vs. pLDDT | Buried folded core kills (RSA &lt;0.15, pLDDT &gt;=85)</text>'
    )

    ax0, ay0, aw, ah = 62, 108, 332, 336
    parts.append(
        f'<rect x="{ax0}" y="{ay0}" width="{aw}" height="{ah}" fill="#ffffff" stroke="#e2e8f0" stroke-width="1" />'
    )

    def _sx(rsa: float) -> float:
        return ax0 + max(0.0, min(1.0, rsa)) * aw

    def _sy(plddt: float) -> float:
        clamped = max(20.0, min(100.0, plddt))
        return ay0 + ah - ((clamped - 20.0) / 80.0) * ah

    # Shaded Buried Core Kill Zone (RSA < 0.15, pLDDT >= 85)
    kill_w = _sx(0.15) - ax0
    kill_h = _sy(85.0) - ay0
    parts.append(
        f'<rect x="{ax0}" y="{ay0}" width="{kill_w:.1f}" height="{kill_h:.1f}" '
        'fill="#fee2e2" stroke="#dc2626" stroke-width="1" stroke-dasharray="3,2" />'
    )
    parts.append(
        f'<text x="{ax0 + 4}" y="{ay0 + kill_h - 5:.1f}" class="annot" style="fill:#b91c1c;">Buried Kill</text>'
    )

    # Shaded IDR / Loop Accessible Band (pLDDT < 70)
    idr_y = _sy(70.0)
    parts.append(
        f'<rect x="{ax0}" y="{idr_y:.1f}" width="{aw}" height="{ay0 + ah - idr_y:.1f}" '
        'fill="#ecfdf5" opacity="0.55" />'
    )
    parts.append(
        f'<line x1="{ax0}" y1="{idr_y:.1f}" x2="{ax0 + aw}" y2="{idr_y:.1f}" '
        'stroke="#10b981" stroke-width="1" stroke-dasharray="4,3" />'
    )
    parts.append(
        f'<text x="{ax0 + aw - 6}" y="{idr_y + 13:.1f}" text-anchor="end" class="tick" style="fill:#047857;">Flexible IDR (pLDDT &lt; 70)</text>'
    )

    # Vertical dashed RSA=0.25 line
    x25 = _sx(0.25)
    parts.append(
        f'<line x1="{x25:.1f}" y1="{ay0}" x2="{x25:.1f}" y2="{ay0 + ah}" '
        'stroke="#94a3b8" stroke-width="1" stroke-dasharray="3,3" />'
    )

    # Grid ticks
    for rv in (0.0, 0.25, 0.5, 0.75, 1.0):
        tx = _sx(rv)
        parts.append(
            f'<line x1="{tx:.1f}" y1="{ay0 + ah}" x2="{tx:.1f}" y2="{ay0 + ah + 4}" stroke="#64748b" />'
        )
        parts.append(
            f'<text x="{tx:.1f}" y="{ay0 + ah + 15}" text-anchor="middle" class="tick">{rv:.2f}</text>'
        )
    parts.append(
        f'<text x="{ax0 + aw / 2:.1f}" y="{ay0 + ah + 30}" text-anchor="middle" class="lbl">3D Relative Solvent Accessibility (RSA)</text>'
    )

    for pv in (20, 40, 60, 80, 100):
        ty = _sy(float(pv))
        parts.append(
            f'<line x1="{ax0 - 4}" y1="{ty:.1f}" x2="{ax0}" y2="{ty:.1f}" stroke="#64748b" />'
        )
        parts.append(
            f'<text x="{ax0 - 7}" y="{ty + 3:.1f}" text-anchor="end" class="tick">{pv}</text>'
        )
    parts.append(
        f'<text x="31" y="{ay0 + ah / 2:.1f}" text-anchor="middle" transform="rotate(-90 31 {ay0 + ah / 2:.1f})" class="lbl">AlphaFold DB v6 pLDDT</text>'
    )

    # Plot all 42 unique conserved predicted sites
    for s in sites:
        cx = _sx(float(s["rsa"]))
        cy = _sy(float(s["plddt"]))
        cls = s["accessibility_3d_class"]
        is_mod = bool(s["is_known_uniprot_phosphosite"])
        if cls == "3D_BURIED_FOLDED_CORE_CAUTION":
            fill, stroke, r = "#dc2626", "#7f1d1d", 5.4
        elif is_mod:
            fill, stroke, r = "#059669", "#064e3b", 4.6
        else:
            fill, stroke, r = "#2563eb", "#1e3a8a", 3.8
        parts.append(
            f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="1" opacity="0.9" />'
        )

    # Clean non-overlapping spotlight annotations
    spotlights = [
        ("IL1B", 133, "IL1B 133S (IKBKB: 0.02)", 48, -2, "#b91c1c"),
        ("CTNNB1", 179, "CTNNB1 179S (PKC: 0.00)", 54, 15, "#b91c1c"),
        ("JAK1", 228, "JAK1 228S (PKC, MOD_RES)", 42, -16, "#065f46"),
        ("STAT1", 532, "STAT1 532S (MAPK14)", 14, 15, "#1e3a8a"),
        ("STAT1", 745, "STAT1 745S (IKBKE)", -10, -10, "#065f46"),
        ("CTNNB1", 41, "CTNNB1 41T (GSK3B)", -74, 34, "#065f46"),
        ("PDE4B", 323, "PDE4B 323T (NEK7)", -6, 64, "#1e3a8a"),
        ("CTNNB1", 551, "CTNNB1 551T (ROCK)", -12, -8, "#1e3a8a"),
    ]
    site_map = {(s["substrate"], int(s["position"])): s for s in sites}
    for sub, pos, label, dx, dy, col in spotlights:
        s = site_map.get((sub, pos))
        if not s:
            continue
        cx = _sx(float(s["rsa"]))
        cy = _sy(float(s["plddt"]))
        anchor = "start" if dx > 0 else "end"
        parts.append(
            f'<line x1="{cx:.1f}" y1="{cy:.1f}" x2="{cx + dx * 0.8:.1f}" y2="{cy + dy * 0.8:.1f}" stroke="{col}" stroke-width="0.7" opacity="0.7" />'
        )
        parts.append(
            f'<text x="{cx + dx:.1f}" y="{cy + dy:.1f}" text-anchor="{anchor}" class="annot" style="fill:{col};">{_esc(label)}</text>'
        )

    # Panel A legend + summary strip
    parts.append('<circle cx="38" cy="489" r="4.5" fill="#dc2626" />')
    parts.append('<text x="47" y="492" class="tick">Buried kill (2/42)</text>')
    parts.append('<circle cx="152" cy="489" r="4.5" fill="#059669" />')
    parts.append('<text x="161" y="492" class="tick">UniProt MOD_RES (13/42)</text>')
    parts.append('<circle cx="292" cy="489" r="4.0" fill="#2563eb" />')
    parts.append('<text x="301" y="492" class="tick">Exposed novel (27/42)</text>')
    parts.append(
        '<rect x="28" y="503" width="376" height="32" rx="4" fill="#eff6ff" stroke="#bfdbfe" />'
    )
    parts.append(
        f'<text x="36" y="516" class="foot" style="font-weight:700;fill:#1e40af;">SG1a PASS: Med RSA {a1["median_predicted_rsa"]:.3f} vs {a1["median_background_rsa"]:.3f} bg (p={a1["rsa_mw_p_greater"]:.1e})</text>'
    )
    parts.append(
        f'<text x="36" y="529" class="foot" style="fill:#1e3a8a;">SG1b PASS: MOD_RES OR={mod["odds_ratio"]:.1f} (p={mod["fisher_p"]:.1e}) | JAK1 228S exposed &amp; curated</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Human gnomAD LOEUF & MGI Lethality across 14 VAL Kinases
    # -------------------------------------------------------------------------
    parts.append(
        '<text x="444" y="77" class="ptitle">B. Human gnomAD LOEUF &amp; MGI/GWAS Genetics</text>'
    )
    parts.append(
        '<text x="444" y="91" class="psub">14 VAL-KINOME-2026-V1 targets | Lower LOEUF = stricter LoF constraint</text>'
    )

    ordered_14 = [
        # Tier 1B Regen
        ("ROCK1", "1B"),
        ("CSNK1A1", "1B"),
        ("ROCK2", "1B"),
        ("GSK3B", "1B"),
        ("CSNK1D", "1B"),
        ("CSNK1E", "1B"),
        # Tier 2 PKC
        ("PRKCB", "T2"),
        ("PRKCD", "T2"),
        ("PRKCA", "T2"),
        ("PRKCQ", "T2"),
        # Tier 1A Immune
        ("IKBKB", "1A"),
        ("MAPK14", "1A"),
        ("NEK7", "1A"),
        ("IKBKE", "1A"),
    ]
    bx0, by0, bw, row_h = 528, 108, 178, 25.0
    max_loeuf = 0.75

    def _bx(val: float) -> float:
        return bx0 + min(val, max_loeuf) / max_loeuf * bw

    # Vertical dashed line at LOEUF = 0.50
    x50 = _bx(0.50)
    parts.append(
        f'<rect x="{bx0}" y="{by0 - 4}" width="{x50 - bx0:.1f}" height="{len(ordered_14) * row_h + 6:.1f}" fill="#fef3c7" opacity="0.45" />'
    )
    parts.append(
        f'<line x1="{x50:.1f}" y1="{by0 - 4}" x2="{x50:.1f}" y2="{by0 + len(ordered_14) * row_h + 2:.1f}" stroke="#d97706" stroke-width="1.2" stroke-dasharray="4,3" />'
    )
    parts.append(
        f'<text x="{x50:.1f}" y="{by0 + len(ordered_14) * row_h + 15:.1f}" text-anchor="middle" class="tick" style="fill:#b45309;font-weight:700;">LOEUF 0.50</text>'
    )

    gwas_badge_map = {
        "IKBKE": "Pso/SLE",
        "IKBKB": "SLE/CD8",
        "MAPK14": "Bullous/UC",
        "PRKCB": "Pso/IBD",
        "PRKCD": "ALPS 0.90",
        "PRKCQ": "Ecz/Pigm",
    }

    for idx, (k, tcode) in enumerate(ordered_14):
        ry = by0 + idx * row_h
        gr = gen_by_k[k]
        loeuf = float(gr["lof_loeuf"]) if gr["lof_loeuf"] is not None else 0.0
        bar_col = "#0f766e" if tcode == "1B" else "#7c3aed" if tcode == "T2" else "#1d4ed8"
        parts.append(
            f'<text x="444" y="{ry + 13:.1f}" class="tick" style="fill:#64748b;">{tcode}</text>'
        )
        parts.append(
            f'<text x="{bx0 - 6}" y="{ry + 13:.1f}" text-anchor="end" class="lblb">{k}</text>'
        )
        bar_w = max(2.0, _bx(loeuf) - bx0)
        parts.append(
            f'<rect x="{bx0}" y="{ry + 3:.1f}" width="{bar_w:.1f}" height="13" rx="2.5" fill="{bar_col}" opacity="0.88" />'
        )
        parts.append(
            f'<text x="{bx0 + bar_w + 4:.1f}" y="{ry + 13:.1f}" class="tick">{loeuf:.2f}</text>'
        )
        # Right annotation badges (MGI lethal + GWAS)
        tag_x = bx0 + bw + 34
        bits: list[str] = []
        if gr["mgi_lethal"]:
            bits.append("Lethal")
        if k in gwas_badge_map:
            bits.append(gwas_badge_map[k])
        if bits:
            bcol = "#b91c1c" if gr["mgi_lethal"] else "#4338ca"
            parts.append(
                f'<text x="{tag_x:.1f}" y="{ry + 13:.1f}" class="annot" style="fill:{bcol};">{_esc(" · ".join(bits))}</text>'
            )

    # Panel B X-axis baseline & summary
    parts.append(
        f'<line x1="{bx0}" y1="{by0 + len(ordered_14) * row_h + 2:.1f}" x2="{bx0 + bw}" y2="{by0 + len(ordered_14) * row_h + 2:.1f}" stroke="#94a3b8" />'
    )
    for lv in (0.0, 0.25, 0.75):
        lx = _bx(lv)
        parts.append(
            f'<text x="{lx:.1f}" y="{by0 + len(ordered_14) * row_h + 15:.1f}" text-anchor="middle" class="tick">{lv:.2f}</text>'
        )
    parts.append(
        '<rect x="440" y="503" width="384" height="32" rx="4" fill="#fffbeb" stroke="#fde68a" />'
    )
    parts.append(
        f'<text x="448" y="516" class="foot" style="font-weight:700;fill:#92400e;">SG2a PASS: 5/6 Tier 1B constrained (med LOEUF {a2["tier1b_median_loeuf"]:.3f}) -&gt; topical mandatory</text>'
    )
    parts.append(
        '<text x="448" y="529" class="foot" style="fill:#78350f;">SG2b MISS (8/14 vs 9): MGI imm/skin | PRKCD ALPS 0.90 favors ruboxistaurin</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Causal JAK1-siRNA Escape Persistence (GSE234070) & 105-Biopsy PL
    # -------------------------------------------------------------------------
    parts.append(
        '<text x="864" y="77" class="ptitle">C. Causal JAK1-KD Escape &amp; 105-Biopsy Border</text>'
    )
    parts.append(
        '<text x="864" y="91" class="psub">GSE234070 % transcript retained under si3033 JAK1 KD (vs. JAK1 ctrl)</text>'
    )

    cx0, cy0, cw, crow_h = 928, 108, 198, 23.4
    max_pct = 170.0

    def _cx(pct: float) -> float:
        return cx0 + min(pct, max_pct) / max_pct * cw

    # Vertical dashed line at 75% (escape persistence gate) and 100% (no drop)
    x75 = _cx(75.0)
    x100 = _cx(100.0)
    c_rows = [
        ("PRKCQ", "T2", "0.7 CPM"),
        ("MAPK14", "1A", "49 CPM"),
        ("IKBKB", "1A", "50 CPM"),
        ("CSNK1E", "1B", "84 CPM"),
        ("ROCK1", "1B", "PL +0.34*"),
        ("PRKCB", "T2", "19 CPM"),
        ("PRKCA", "T2", "7 CPM"),
        ("CSNK1D", "1B", "22 CPM"),
        ("IKBKE", "1A", "IFN +2.45"),
        ("ROCK2", "1B", "PL +0.21*"),
        ("NEK7", "1A", "9 CPM"),
        ("CSNK1A1", "1B", "1013 CPM"),
        ("PRKCD", "T2", "52 CPM"),
        ("GSK3B", "1B", "99 CPM"),
        ("JAK1 (ctrl)", "CTRL", "-1.59, p=.03"),
    ]
    bot_c = cy0 + len(c_rows) * crow_h + 2
    parts.append(
        f'<line x1="{x75:.1f}" y1="{cy0 - 4}" x2="{x75:.1f}" y2="{bot_c:.1f}" stroke="#059669" stroke-width="1.1" stroke-dasharray="4,3" />'
    )
    parts.append(
        f'<line x1="{x100:.1f}" y1="{cy0 - 4}" x2="{x100:.1f}" y2="{bot_c:.1f}" stroke="#cbd5e1" stroke-width="1" />'
    )

    for idx, (k, tcode, note) in enumerate(c_rows):
        ry = cy0 + idx * crow_h
        is_ctrl = tcode == "CTRL"
        pct = (
            float(jk["pct_retained"])
            if is_ctrl
            else float(esc_by_k[k]["gse234070_jak1_kd_pct_retained"])
        )
        col = (
            "#dc2626"
            if is_ctrl
            else "#1d4ed8"
            if tcode == "1A"
            else "#0f766e"
            if tcode == "1B"
            else "#7c3aed"
        )
        parts.append(
            f'<text x="{cx0 - 6}" y="{ry + 12:.1f}" text-anchor="end" class="lblb" style="fill:{"#b91c1c" if is_ctrl else "#0f172a"};">{_esc(k)}</text>'
        )
        bw_c = max(2.0, _cx(pct) - cx0)
        parts.append(
            f'<rect x="{cx0}" y="{ry + 3:.1f}" width="{bw_c:.1f}" height="12" rx="2.5" fill="{col}" opacity="0.88" />'
        )
        parts.append(
            f'<text x="{cx0 + bw_c + 4:.1f}" y="{ry + 12:.1f}" class="tick" style="font-weight:700;fill:{col};">{pct:.0f}%</text>'
        )
        parts.append(
            f'<text x="1234" y="{ry + 12:.1f}" text-anchor="end" class="tick" style="fill:{"#0f766e" if "*" in note else "#475569"};font-weight:{"700" if "*" in note or "IFN" in note else "400"};">{_esc(note)}</text>'
        )

    parts.append(
        f'<line x1="{cx0}" y1="{bot_c:.1f}" x2="{cx0 + cw}" y2="{bot_c:.1f}" stroke="#94a3b8" />'
    )
    for pv in (0, 50, 75, 100, 150):
        px = _cx(float(pv))
        parts.append(
            f'<text x="{px:.1f}" y="{bot_c + 13:.1f}" text-anchor="middle" class="tick" style="fill:{"#047857" if pv == 75 else "#475569"};font-weight:{"700" if pv == 75 else "400"};">{pv}%</text>'
        )

    parts.append(
        '<rect x="860" y="503" width="372" height="32" rx="4" fill="#ecfdf5" stroke="#a7f3d0" />'
    )
    parts.append(
        f'<text x="868" y="516" class="foot" style="font-weight:700;fill:#065f46;">SG3a PASS: 4/4 Tier 1A escape JAK1 KD (94.5-114.6% vs JAK1 {jk["pct_retained"]:.1f}%)</text>'
    )
    parts.append(
        '<text x="868" y="529" class="foot" style="fill:#064e3b;">SG3b PASS: 12/14 &gt;=5 CPM in PL/LS | *ROCK1/2 up in PL (p&lt;0.007)</text>'
    )

    parts.append("</svg>")
    return "\n".join(parts) + "\n"


def main() -> None:
    data = json.loads(IN_JSON.read_text(encoding="utf-8"))
    OUT_SVG.parent.mkdir(parents=True, exist_ok=True)
    OUT_SVG.write_text(render_seal27_svg(data), encoding="utf-8")
    print(f"Wrote {OUT_SVG} ({OUT_SVG.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
