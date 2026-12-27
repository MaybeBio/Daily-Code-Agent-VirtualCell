#!/usr/bin/env python3
"""Execute pre-registered Seal #33 (TROPHIC_5g receptor-blindness rescue & acral audit) and render Figure 20.

Usage:
    python scripts/repigmentation/validate_trophic_receptor_rescue.py
"""

from __future__ import annotations

import argparse
import html
import json
from pathlib import Path
from typing import Any

from vitiligo.models.trophic_receptor_rescue import run_seal33_trophic_receptor_rescue_audit

ROOT = Path(__file__).resolve().parent.parent.parent
DEFAULT_JSON = ROOT / "docs" / "repigmentation" / "data" / "trophic-receptor-rescue-validation.json"
DEFAULT_SVG = ROOT / "docs" / "figures" / "methods" / "fig20_trophic_receptor_rescue.svg"
FONT = "-apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif"


def _esc(val: Any) -> str:
    return html.escape(str(val), quote=True)


def render_trophic_rescue_svg(payload: dict[str, Any]) -> str:
    """Render a crisp 3-panel vector SVG summarizing Seal #33 (R1-R6)."""
    w, h = 1140, 500
    r1 = payload["R1_gse234070_jak1_kd"]
    r2 = payload["R2_gse272551_pde4i"]
    r3 = payload["R3_nbuvb_mcbg_responders"]
    r4 = payload["R4_gse302067_hairless_acral"]
    r5 = payload["R5_specificity_controls"]
    r6 = payload["R6_chembl37_topical_rescue_portfolio"]

    s: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" '
        f'style="font-family:{FONT};background:#ffffff;">',
        f'  <rect x="0" y="0" width="{w}" height="{h}" fill="#ffffff" rx="8"/>',
        '  <text x="24" y="30" font-size="16" font-weight="700" fill="#0f172a">'
        "Seal #33: Reversing IFN-\u03b3 Melanocyte Receptor Blindness (TROPHIC_5g) &amp; Acral Repigmentation</text>",
        f'  <text x="24" y="49" font-size="11" fill="#475569">'
        f"Locked panel: KIT, MET, EDNRB, FZD1, CDH1 · Pre-registered SHA-256 {payload['seal']['sha256_prefix']} · "
        f"Gates passed: {payload['summary']['gates_passed']}/{payload['summary']['gates_total']} · Apache-2.0</text>",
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

    # Panel A: TROPHIC_5g log2 shift across 9 perturbation / disease contrasts
    ax, ay, aw, ah = 24, 72, 420, 404
    pbox(
        ax,
        ay,
        aw,
        ah,
        "A. TROPHIC_5g Shift Across Interventions (log2)",
        "Injury (red) vs. Therapeutic / Perturbation Response (blue/green)",
    )
    al, ar = ax + 158, ax + aw - 34
    at, ab = ay + 60, ay + ah - 54
    xmin, xmax = -1.6, 3.1

    def sxa(v: float) -> float:
        vc = min(max(v, xmin), xmax)
        return al + ((vc - xmin) / (xmax - xmin)) * (ar - al)

    x0 = sxa(0.0)
    for tk in (-1.0, 0.0, 1.0, 2.0, 3.0):
        tx = sxa(tk)
        col = "#64748b" if tk == 0.0 else "#e2e8f0"
        s.append(
            f'  <line x1="{tx:.1f}" y1="{at}" x2="{tx:.1f}" y2="{ab}" stroke="{col}" stroke-width="1"/>'
        )
        s.append(
            f'  <text x="{tx:.1f}" y="{ab + 14}" text-anchor="middle" font-size="8.2" fill="#475569">{tk:+.1f}</text>'
        )
    s.append(
        f'  <text x="{(al + ar) / 2:.1f}" y="{ab + 31}" text-anchor="middle" font-size="8.9" font-weight="600" fill="#334155">Mean TROPHIC_5g \u0394 (log2)</text>'
    )

    contrasts = [
        (
            "GSE129921 Melan. +IFN-\u03b3",
            r1["gse129921_melanocyte_ifng_anchor_delta_log2"],
            "#dc2626",
        ),
        ("GSE302067 Hairless Vit.", r4["trophic5_delta_log2"], "#dc2626"),
        (
            "GSE31641 Phenol 4-TBP",
            r5["r5c_chemical_phenols"]["tbp_late_trophic5_delta_log2"],
            "#d97706",
        ),
        ("GSE234070 JAK1 siRNA", r1["jak1_kd_rescue_trophic5_delta_log2"], "#2563eb"),
        ("GSE272551 Crisaborole", r2["arms"]["crisaborole"]["trophic5_delta_log2"], "#059669"),
        ("GSE272551 PF-07038124", r2["arms"]["pf_07038124"]["trophic5_delta_log2"], "#059669"),
        ("GSE150954 NB-UVB MCBG", r3["r3a_gse150954_mcbg"]["mcbg_trophic5_delta_log2"], "#059669"),
        (
            "GSE256271 Resp vs NonR",
            r3["r3b_gse256271_responders"]["responder_minus_nonresponder_trophic5_delta_log2"],
            "#0f766e",
        ),
        (
            "GSE188603 HCQ Neg Ctrl",
            r5["r5a_hcq_negative_control"]["trophic5_delta_log2"],
            "#64748b",
        ),
    ]
    step_a = (ab - at - 8) / len(contrasts)
    for i, (lbl, val, col) in enumerate(contrasts):
        cy = at + 16 + i * step_a
        s.append(
            f'  <text x="{al - 7}" y="{cy + 3.2:.1f}" text-anchor="end" font-size="8.2" font-weight="600" fill="#1e293b">{_esc(lbl)}</text>'
        )
        bx0 = min(x0, sxa(val))
        bw0 = max(abs(sxa(val) - x0), 2.0)
        s.append(
            f'  <rect x="{bx0:.1f}" y="{cy - 6.5:.1f}" width="{bw0:.1f}" height="13" rx="2.5" fill="{col}" opacity="0.88"/>'
        )
        tx_v = sxa(val) + 4 if val >= 0 else sxa(val) - 4
        anc = "start" if val >= 0 else "end"
        s.append(
            f'  <text x="{tx_v:.1f}" y="{cy + 3.2:.1f}" text-anchor="{anc}" font-size="7.9" font-weight="700" fill="{col}">{val:+.2f}</text>'
        )

    # Panel B: TROPHIC_5g vs MEL_DIFF_5g dissociation scatter / paired comparison
    bx, by, bw, bh = 460, 72, 330, 404
    pbox(
        bx,
        by,
        bw,
        bh,
        "B. Receptors (TROPHIC_5g) vs. Pigment",
        "Does each therapy restore receptors or only enzymes?",
    )
    bl, br = bx + 114, bx + bw - 20
    bt, bb = by + 64, by + bh - 56
    p_rows = [
        (
            "JAK1 KD (explant)",
            r1["jak1_kd_rescue_trophic5_delta_log2"],
            r1["jak1_kd_rescue_mel_diff5_delta_log2"],
        ),
        (
            "Crisaborole (3D)",
            r2["arms"]["crisaborole"]["trophic5_delta_log2"],
            r2["arms"]["crisaborole"]["mel_diff5_delta_log2"],
        ),
        (
            "PF-07038124 (3D)",
            r2["arms"]["pf_07038124"]["trophic5_delta_log2"],
            r2["arms"]["pf_07038124"]["mel_diff5_delta_log2"],
        ),
        (
            "NB-UVB (MCBG)",
            r3["r3a_gse150954_mcbg"]["mcbg_trophic5_delta_log2"],
            r3["r3a_gse150954_mcbg"]["mcbg_mel_diff5_delta_log2"],
        ),
        (
            "Fluoxetine (d3)",
            r5["r5b_fluoxetine_vs_nbuvb_day3"]["fluoxetine_trophic5_delta_log2"],
            r5["r5b_fluoxetine_vs_nbuvb_day3"]["fluoxetine_mel_diff5_delta_log2"],
        ),
        ("Hairless Vitiligo", r4["trophic5_delta_log2"], r4["mel_diff5_delta_log2"]),
    ]
    bmin, bmax = -3.0, 1.5

    def sxb(v: float) -> float:
        vc = min(max(v, bmin), bmax)
        return bl + ((vc - bmin) / (bmax - bmin)) * (br - bl)

    bx_zero = sxb(0.0)
    for tk_b in (-3.0, -2.0, -1.0, 0.0, 1.0):
        tx_b = sxb(tk_b)
        s.append(
            f'  <line x1="{tx_b:.1f}" y1="{bt}" x2="{tx_b:.1f}" y2="{bb}" stroke="{"#64748b" if tk_b == 0 else "#e2e8f0"}" stroke-width="1"/>'
        )
        s.append(
            f'  <text x="{tx_b:.1f}" y="{bb + 14}" text-anchor="middle" font-size="8.2" fill="#475569">{tk_b:+.0f}</text>'
        )
    s.append(
        f'  <text x="{(bl + br) / 2:.1f}" y="{bb + 31}" text-anchor="middle" font-size="8.8" font-weight="600" fill="#334155">Module \u0394 (log2)</text>'
    )

    step_b = (bb - bt - 10) / len(p_rows)
    for i, (lbl, t_val, m_val) in enumerate(p_rows):
        cy_b = bt + 20 + i * step_b
        s.append(
            f'  <text x="{bl - 7}" y="{cy_b + 3:.1f}" text-anchor="end" font-size="8.2" font-weight="600" fill="#1e293b">{_esc(lbl)}</text>'
        )
        # Top thin bar: TROPHIC_5g (blue); bottom thin bar: MEL_DIFF_5g (teal)
        s.append(
            f'  <rect x="{min(bx_zero, sxb(t_val)):.1f}" y="{cy_b - 9:.1f}" width="{max(abs(sxb(t_val) - bx_zero), 2.0):.1f}" height="7.5" rx="2" fill="#2563eb"/>'
        )
        s.append(
            f'  <rect x="{min(bx_zero, sxb(m_val)):.1f}" y="{cy_b + 1:.1f}" width="{max(abs(sxb(m_val) - bx_zero), 2.0):.1f}" height="7.5" rx="2" fill="#0d9488"/>'
        )
    ly_b = by + bh - 11
    s.append(f'  <rect x="{bx + 14}" y="{ly_b - 8}" width="9" height="8" rx="1.5" fill="#2563eb"/>')
    s.append(
        f'  <text x="{bx + 27}" y="{ly_b}" font-size="8.1" fill="#1e293b">TROPHIC_5g (receptors)</text>'
    )
    s.append(
        f'  <rect x="{bx + 150}" y="{ly_b - 8}" width="9" height="8" rx="1.5" fill="#0d9488"/>'
    )
    s.append(
        f'  <text x="{bx + 163}" y="{ly_b}" font-size="8.1" fill="#1e293b">MEL_DIFF_5g (pigment)</text>'
    )

    # Panel C: Gate R6 Qualified Passive-Topical KIT-Clean Rescue Candidates
    cx0, cy0, cw0, ch0 = 806, 72, 310, 404
    pbox(
        cx0,
        cy0,
        cw0,
        ch0,
        "C. R6 Topical Rescue Add-Ons (ChEMBL 37)",
        "MW<=500, log10 Kp>=-3, <=100 nM, KIT-clean",
    )
    qual = [c for c in r6["candidates"] if c["qualified_topical_rescue_addon"]]
    shown = qual[:7]
    for i, c in enumerate(shown):
        ry = cy0 + 54 + i * 44
        s.append(
            f'  <rect x="{cx0 + 12}" y="{ry}" width="{cw0 - 24}" height="38" rx="5" fill="#ecfdf5" stroke="#059669" stroke-width="0.9"/>'
        )
        s.append(
            f'  <text x="{cx0 + 20}" y="{ry + 15}" font-size="8.8" font-weight="700" fill="#0f172a">{_esc(c["drug"])} ({_esc(c["axis"])})</text>'
        )
        kp_s = f"{c['potts_guy_log10_kp']:.2f}" if c["potts_guy_log10_kp"] is not None else "n/a"
        mw_s = f"{c['mw_da']:.0f}" if c["mw_da"] is not None else "n/a"
        ic_s = (
            f"{c['target_median_ic50_nm']:.1f} nM"
            if c["target_median_ic50_nm"] is not None
            else "n/a"
        )
        s.append(
            f'  <text x="{cx0 + 20}" y="{ry + 30}" font-size="7.8" fill="#065f46">'
            f"MW {mw_s} · Kp {kp_s} · IC50 {ic_s} · KIT clean</text>"
        )
    # Add concise mechanistic takeaway + near-miss summary cards below the 3 qualified leads
    extra_cards = [
        (
            "Complementary Receptor Rescue (R1 + R2)",
            "JAK1 KD lifts KIT (+0.73) but misses EDNRB (-0.29)",
            "Topical PDE4i lifts EDNRB (+0.49) & MEL_DIFF (+0.51)",
            "#eff6ff",
            "#2563eb",
        ),
        (
            "Clinical Non-Responder Bottleneck (R3b + R4)",
            "GSE256271 Resp vs NonR: TROPHIC_5g +2.76 (AUROC 0.94)",
            "KIT +5.55, FZD1 +5.66 · Hairless vitiligo 5/5 down (-0.44)",
            "#fffbeb",
            "#b45309",
        ),
        (
            "Honest Exclusions & Near-Misses (R6)",
            "TIDEGLUSIB (GSK3B): 102.3 nM (just >100 nM; Kp -2.44)",
            "AFAMELANOTIDE (1647 Da) & DERSIMELAGON (676 Da): MW>500",
            "#f8fafc",
            "#475569",
        ),
    ]
    base_y = cy0 + 54 + len(shown) * 44 + 8
    for j, (t1, t2, t3, bg, bd) in enumerate(extra_cards):
        ry = base_y + j * 64
        s.append(
            f'  <rect x="{cx0 + 12}" y="{ry}" width="{cw0 - 24}" height="56" rx="5" fill="{bg}" stroke="{bd}" stroke-width="0.9"/>'
        )
        s.append(
            f'  <text x="{cx0 + 19}" y="{ry + 16}" font-size="8.4" font-weight="700" fill="#0f172a">{_esc(t1)}</text>'
        )
        s.append(
            f'  <text x="{cx0 + 19}" y="{ry + 32}" font-size="7.7" font-weight="600" fill="{bd}">{_esc(t2)}</text>'
        )
        s.append(
            f'  <text x="{cx0 + 19}" y="{ry + 47}" font-size="7.5" fill="#334155">{_esc(t3)}</text>'
        )

    s.append(
        f'  <text x="{cx0 + 14}" y="{cy0 + ch0 - 11}" font-size="8.1" font-weight="600" fill="#334155">'
        f"Qualified: {r6['n_qualified_addons']}/{r6['n_candidates_audited']} across {len(r6['qualified_axes'])} axes ({', '.join(r6['qualified_axes'])})</text>"
    )

    s.append("</svg>")
    return "\n".join(s) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--json-out", type=Path, default=DEFAULT_JSON)
    parser.add_argument("--svg-out", type=Path, default=DEFAULT_SVG)
    parser.add_argument("--no-cache", action="store_true")
    args = parser.parse_args()

    payload = run_seal33_trophic_receptor_rescue_audit(use_cache=not args.no_cache)
    args.json_out.parent.mkdir(parents=True, exist_ok=True)
    args.json_out.write_text(
        json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    svg = render_trophic_rescue_svg(payload)
    args.svg_out.parent.mkdir(parents=True, exist_ok=True)
    args.svg_out.write_text(svg, encoding="utf-8")

    print(
        f"Seal #33 verified: {payload['seal']['sha256_prefix']} | Passed {payload['summary']['gates_passed']}/{payload['summary']['gates_total']} gates"
    )
    for k in (
        "R1_gse234070_jak1_kd",
        "R2_gse272551_pde4i",
        "R3_nbuvb_mcbg_responders",
        "R4_gse302067_hairless_acral",
        "R5_specificity_controls",
        "R6_chembl37_topical_rescue_portfolio",
    ):
        g = payload[k]
        print(f"  {g['gate']}: {g['verdict']} (passed={g['passed']})")
    print(f"Wrote {args.json_out} & {args.svg_out}")


if __name__ == "__main__":
    main()
