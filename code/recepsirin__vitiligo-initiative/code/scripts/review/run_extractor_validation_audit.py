#!/usr/bin/env python3
"""Build the relation-extractor structural audit + offline N=400 annotator workbench, validate CSVs, or score dual annotations.

Usage:
    python scripts/review/run_extractor_validation_audit.py build
    python scripts/review/run_extractor_validation_audit.py build-workbench
    python scripts/review/run_extractor_validation_audit.py validate --csv annotator_a.csv
    python scripts/review/run_extractor_validation_audit.py score --annotator-a a.csv --annotator-b b.csv
"""

from __future__ import annotations

import argparse
import html
import json
import sys
from pathlib import Path
from typing import Any

from vitiligo.relations.annotator_workbench import build_annotator_workbench_html
from vitiligo.relations.validation_audit import (
    DEFAULT_DB_PATH,
    render_human_validation_markdown,
    run_structural_extractor_audit,
    score_dual_annotations,
    validate_annotator_csv,
    write_blind_sheet_csv,
)

ROOT = Path(__file__).resolve().parent.parent.parent
REL_DIR = ROOT / "docs" / "relations"
DEFAULT_AUDIT_JSON = REL_DIR / "extractor-structural-audit.json"
DEFAULT_BLIND_CSV = REL_DIR / "extractor-validation-blind-sheet.csv"
DEFAULT_KEY_JSON = REL_DIR / "extractor-validation-key.json"
DEFAULT_WORKBENCH_HTML = REL_DIR / "annotator-workbench.html"
DEFAULT_SVG = ROOT / "docs" / "figures" / "methods" / "fig19_extractor_audit.svg"
FONT = "-apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif"


def _esc(val: Any) -> str:
    return html.escape(str(val), quote=True)


def render_extractor_audit_svg(audit: dict[str, Any]) -> str:
    """Render a publication-grade 3-panel vector SVG of the relation-extractor structural audit."""
    w, h = 1140, 490
    cs = audit["corpus_summary"]
    by_pred = audit["by_predicate"]
    cal = audit["confidence_calibration_vs_independent_corroboration"]
    by_sec = audit["by_section"]

    s: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" '
        f'style="font-family:{FONT};background:#ffffff;">',
        f'  <rect x="0" y="0" width="{w}" height="{h}" fill="#ffffff" rx="8"/>',
        '  <text x="24" y="30" font-size="16" font-weight="700" fill="#0f172a">'
        "Automated Structural, Cross-Database &amp; Provenance Audit of vitiligo-relation-extractor</text>",
        f'  <text x="24" y="49" font-size="11" fill="#475569">'
        f"All {cs['extractor_edges']:,} extracted edges ({cs['extractor_snippets']:,} snippets, biored-biomedbert-silver-gold) · "
        f"Structural/corroboration signals (not human precision) · Paired with blinded N=400 2-annotator pack</text>",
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

    # Panel A (left): Independent Corroboration Rate by Predicate (Curated DBs vs Any Independent)
    ax, ay, aw, ah = 24, 72, 396, 396
    pbox(
        ax,
        ay,
        aw,
        ah,
        "A. Cross-Database Corroboration by Predicate",
        "Curated DBs (ChEMBL/Trials/GWAS) vs. +PubTator 3.0",
    )
    al, ar = ax + 116, ax + aw - 56
    at, ab = ay + 64, ay + ah - 62

    def sxa(pct: float) -> float:
        return al + (pct / 70.0) * (ar - al)

    for tick_a in (0, 20, 40, 60):
        tx = sxa(float(tick_a))
        s.append(
            f'  <line x1="{tx:.1f}" y1="{at}" x2="{tx:.1f}" y2="{ab}" stroke="#e2e8f0" stroke-width="1"/>'
        )
        s.append(
            f'  <text x="{tx:.1f}" y="{ab + 14}" text-anchor="middle" font-size="8.4" fill="#475569">{tick_a}%</text>'
        )
    s.append(
        f'  <text x="{(al + ar) / 2:.1f}" y="{ab + 31}" text-anchor="middle" font-size="9" font-weight="600" fill="#334155">Independently Corroborated Edges (%)</text>'
    )

    pred_order = ["TREATS", "CAUSES", "TARGETS", "ACTIVATES", "ASSOCIATED_WITH", "INHIBITS"]
    step_a = (ab - at - 10) / len(pred_order)
    for i, pred in enumerate(pred_order):
        m = by_pred[pred]
        cy = at + 18 + i * step_a
        any_pct = 100.0 * m["any_independent_corroboration_rate"]
        cur_pct = 100.0 * m["curated_corroboration_rate"]
        s.append(
            f'  <text x="{al - 7}" y="{cy + 3.5:.1f}" text-anchor="end" font-size="8.6" font-weight="700" fill="#0f172a">{_esc(pred)}</text>'
        )
        s.append(
            f'  <rect x="{al:.1f}" y="{cy - 8:.1f}" width="{max(sxa(any_pct) - al, 2.0):.1f}" height="16" rx="3" fill="#93c5fd"/>'
        )
        if cur_pct > 0:
            s.append(
                f'  <rect x="{al:.1f}" y="{cy - 8:.1f}" width="{max(sxa(cur_pct) - al, 2.0):.1f}" height="16" rx="3" fill="#1d4ed8"/>'
            )
        s.append(
            f'  <text x="{sxa(any_pct) + 5:.1f}" y="{cy + 3.5:.1f}" font-size="8.2" font-weight="700" fill="#1e293b">{any_pct:.1f}% (n={m["edges"]:,})</text>'
        )

    ly_a = ay + ah - 11
    s.append(
        f'  <rect x="{ax + 14}" y="{ly_a - 8}" width="10" height="8" rx="1.5" fill="#1d4ed8"/>'
    )
    s.append(f'  <text x="{ax + 28}" y="{ly_a}" font-size="8.2" fill="#1e293b">Curated DBs</text>')
    s.append(
        f'  <rect x="{ax + 106}" y="{ly_a - 8}" width="10" height="8" rx="1.5" fill="#93c5fd"/>'
    )
    s.append(
        f'  <text x="{ax + 120}" y="{ly_a}" font-size="8.2" fill="#1e293b">Curated + PubTator 3.0</text>'
    )

    # Panel B (middle): Score Calibration vs. Independent Corroboration
    bx, by, bw, bh = 436, 72, 344, 396
    pbox(
        bx,
        by,
        bw,
        bh,
        "B. Model Score vs. Independent Corroboration",
        "Does higher extractor logit predict external agreement?",
    )
    bl, br = bx + 54, bx + bw - 22
    bt, bb = by + 68, by + bh - 82

    def syb(pct: float) -> float:
        return bb - (pct / 40.0) * (bb - bt)

    for tick_b in (0, 10, 20, 30, 40):
        ty = syb(float(tick_b))
        s.append(
            f'  <line x1="{bl}" y1="{ty:.1f}" x2="{br}" y2="{ty:.1f}" stroke="#e2e8f0" stroke-width="1"/>'
        )
        s.append(
            f'  <text x="{bl - 7}" y="{ty + 3:.1f}" text-anchor="end" font-size="8.4" fill="#475569">{tick_b}%</text>'
        )

    bins = ["[0.80, 0.90)", "[0.90, 0.95)", "[0.95, 0.99)", "[0.99, 1.00]"]
    bin_labels = [
        "0.80\u20130.90",
        "0.90\u20130.95",
        "0.95\u20130.99",
        "0.99\u20131.00",
    ]
    slot_w = (br - bl) / len(bins)
    pts: list[tuple[float, float]] = []
    for i, (bk, blbl) in enumerate(zip(bins, bin_labels, strict=True)):
        bm = cal[bk]
        cx_b = bl + (i + 0.5) * slot_w
        pct_any = 100.0 * bm["any_independent_rate"]
        lo_p, hi_p = 100.0 * bm["any_independent_ci95"][0], 100.0 * bm["any_independent_ci95"][1]
        pct_cur = 100.0 * bm["curated_rate"]
        bar_w = slot_w * 0.48
        s.append(
            f'  <rect x="{cx_b - bar_w / 2:.1f}" y="{syb(pct_any):.1f}" width="{bar_w:.1f}" '
            f'height="{max(bb - syb(pct_any), 2.0):.1f}" rx="3" fill="#bfdbfe" stroke="#3b82f6" stroke-width="1"/>'
        )
        s.append(
            f'  <rect x="{cx_b - bar_w / 2:.1f}" y="{syb(pct_cur):.1f}" width="{bar_w:.1f}" '
            f'height="{max(bb - syb(pct_cur), 1.5):.1f}" rx="2" fill="#1d4ed8"/>'
        )
        # Wilson 95% CI whisker on top
        s.append(
            f'  <line x1="{cx_b:.1f}" y1="{syb(lo_p):.1f}" x2="{cx_b:.1f}" y2="{syb(hi_p):.1f}" stroke="#0f172a" stroke-width="1.4"/>'
        )
        pts.append((cx_b, syb(pct_any)))
        s.append(
            f'  <text x="{cx_b:.1f}" y="{syb(hi_p) - 6:.1f}" text-anchor="middle" font-size="8.4" font-weight="700" fill="#1d4ed8">{pct_any:.1f}%</text>'
        )
        s.append(
            f'  <text x="{cx_b:.1f}" y="{bb + 15}" text-anchor="middle" font-size="8.2" font-weight="600" fill="#1e293b">{blbl}</text>'
        )
        s.append(
            f'  <text x="{cx_b:.1f}" y="{bb + 28}" text-anchor="middle" font-size="7.6" fill="#64748b">n={bm["edges"]:,}</text>'
        )
    poly = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
    s.append(
        f'  <polyline points="{poly}" fill="none" stroke="#1d4ed8" stroke-width="1.8" stroke-dasharray="3,2"/>'
    )
    s.append(
        f'  <text x="{(bl + br) / 2:.1f}" y="{bb + 47}" text-anchor="middle" font-size="9" font-weight="600" fill="#334155">Max Extractor Probability Bin (edges)</text>'
    )
    s.append(
        f'  <text x="{bx + 14}" y="{by + bh - 11}" font-size="8.1" fill="#64748b">'
        "Whiskers = Wilson 95% CI; dark fill = curated DBs only.</text>"
    )

    # Panel C (right): Section Provenance Skew & Linguistic Risk / Blind Pack Summary
    cx0, cy0, cw0, ch0 = 796, 72, 320, 396
    pbox(
        cx0,
        cy0,
        cw0,
        ch0,
        "C. Section Provenance & Blinded Pack",
        "Primary Results vs. Secondary Background Citations",
    )
    sec_top = ["INTRO", "DISCUSS", "RESULTS", "METHODS", "ABSTRACT", "CONCL", "CASE", "REGISTRY"]
    sl, sr = cx0 + 76, cx0 + cw0 - 52
    st, sb = cy0 + 58, cy0 + 244

    def sxc(pct: float) -> float:
        return sl + (pct / 55.0) * (sr - sl)

    step_c = (sb - st) / len(sec_top)
    for i, sec in enumerate(sec_top):
        sm = by_sec.get(sec)
        if not sm:
            continue
        cy_c = st + 10 + i * step_c
        sh_pct = 100.0 * sm["share"]
        col = "#059669" if sm["section_tier"] == "primary" else "#94a3b8"
        s.append(
            f'  <text x="{sl - 6}" y="{cy_c + 3:.1f}" text-anchor="end" font-size="8.2" font-weight="600" fill="#1e293b">{_esc(sec)}</text>'
        )
        s.append(
            f'  <rect x="{sl:.1f}" y="{cy_c - 6:.1f}" width="{max(sxc(sh_pct) - sl, 2.0):.1f}" height="12" rx="2" fill="{col}"/>'
        )
        s.append(
            f'  <text x="{sxc(sh_pct) + 4:.1f}" y="{cy_c + 3:.1f}" font-size="8" font-weight="600" fill="#334155">{sh_pct:.1f}%</text>'
        )

    # Summary cards at bottom of Panel C
    prim_pct = round(100.0 * cs["primary_section_share"], 1)
    sec_pct = round(100.0 - prim_pct, 1)
    conf_parts = [
        f"{by_pred[p]['curated_polarity_conflicts']} {'ACT' if p == 'ACTIVATES' else p}"
        for p in ("CAUSES", "INHIBITS", "TREATS", "ACTIVATES")
        if by_pred.get(p, {}).get("curated_polarity_conflicts", 0) > 0
    ]
    cards_c = [
        (
            f"Primary vs. Secondary: {prim_pct:.1f}% vs. {sec_pct:.1f}%",
            f"Entities grounded: {100 * cs['both_entities_in_snippet_rate']:.1f}% · Negation: {100 * cs['negation_cue_rate']:.1f}% · Hedging: {100 * cs['hedging_cue_rate']:.1f}%",
            f"Curated polarity conflicts: {cs['curated_polarity_conflict_count']} ({', '.join(conf_parts)})",
            "#fffbeb",
            "#b45309",
        ),
        (
            "Blinded 2-Annotator Validation Pack (N=400)",
            "49 TARGETS (100% census) + 71 TREATS + 4x70 major preds",
            "Model scores & DB labels withheld · Cohen's kappa + Wilson CI CLI ready",
            "#ecfdf5",
            "#059669",
        ),
    ]
    for i, (t1, t2, t3, bg, bd) in enumerate(cards_c):
        ry = cy0 + 258 + i * 64
        s.append(
            f'  <rect x="{cx0 + 12}" y="{ry}" width="{cw0 - 24}" height="56" rx="5" fill="{bg}" stroke="{bd}" stroke-width="1"/>'
        )
        s.append(
            f'  <text x="{cx0 + 19}" y="{ry + 16}" font-size="8.6" font-weight="700" fill="#0f172a">{_esc(t1)}</text>'
        )
        s.append(
            f'  <text x="{cx0 + 19}" y="{ry + 32}" font-size="7.9" fill="{bd}" font-weight="600">{_esc(t2)}</text>'
        )
        s.append(
            f'  <text x="{cx0 + 19}" y="{ry + 47}" font-size="7.6" fill="#334155">{_esc(t3)}</text>'
        )

    s.append("</svg>")
    return "\n".join(s) + "\n"


def render_human_validation_svg(result: dict[str, Any]) -> str:
    """Render a 3-panel publication SVG summarizing completed dual-annotator human validation."""
    w, h = 1140, 470
    ov = result["overall_precision"]
    cw = result.get("corpus_weighted_precision")
    iaa = result["inter_annotator_agreement"]
    by_pred = result["by_predicate"]
    by_bin = result["by_confidence_bin"]
    errs = result["error_taxonomy_counts"]

    sub_parts = [
        f"Mode: {result['gold_evaluation_mode']} (N={ov['n']})",
        f"Unweighted precision: {100 * ov['precision']:.1f}%",
        f"4-way kappa={iaa['four_way_unweighted']['kappa']:.3f} / binary kappa={iaa['binary_correct_vs_error']['kappa']:.3f}",
    ]
    if cw is not None:
        sub_parts.insert(
            2,
            f"Corpus-weighted: {100 * cw['weighted_precision']:.1f}% ({cw['corpus_edges_covered']:,} edges)",
        )

    s: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" '
        f'style="font-family:{FONT};background:#ffffff;">',
        f'  <rect x="0" y="0" width="{w}" height="{h}" fill="#ffffff" rx="8"/>',
        '  <text x="24" y="30" font-size="16" font-weight="700" fill="#0f172a">'
        "Blinded Dual-Annotator Human Precision Audit of vitiligo-relation-extractor</text>",
        f'  <text x="24" y="49" font-size="10.5" fill="#475569">{_esc(" · ".join(sub_parts))}</text>',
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
            f'  <text x="{x + 14}" y="{y + 37}" font-size="9.3" fill="#64748b">{_esc(sub)}</text>'
        )

    # Panel A: Per-Predicate Human Precision Forest Plot (Wilson 95% CI)
    ax, ay, aw, ah = 24, 72, 404, 376
    pbox(ax, ay, aw, ah, "A. Per-Predicate Human Precision", "Point estimate + exact Wilson 95% CI")
    al, ar = ax + 114, ax + aw - 78
    at, ab = ay + 62, ay + ah - 54

    def sxa(pct: float) -> float:
        return al + (max(0.0, min(100.0, pct)) / 100.0) * (ar - al)

    for tick in (0, 25, 50, 75, 100):
        tx = sxa(float(tick))
        s.append(
            f'  <line x1="{tx:.1f}" y1="{at}" x2="{tx:.1f}" y2="{ab}" stroke="#e2e8f0" stroke-width="1"/>'
        )
        s.append(
            f'  <text x="{tx:.1f}" y="{ab + 14}" text-anchor="middle" font-size="8.4" fill="#475569">{tick}%</text>'
        )

    ref_pct = 100.0 * (cw["weighted_precision"] if cw is not None else ov["precision"])
    rx = sxa(ref_pct)
    s.append(
        f'  <line x1="{rx:.1f}" y1="{at}" x2="{rx:.1f}" y2="{ab}" stroke="#059669" stroke-width="1.3" stroke-dasharray="4,3"/>'
    )
    preds = sorted(by_pred.keys(), key=lambda p: -by_pred[p]["precision"])
    step_a = (ab - at - 12) / max(len(preds), 1)
    for i, pred in enumerate(preds):
        m = by_pred[pred]
        cy = at + 18 + i * step_a
        p_pct = 100.0 * m["precision"]
        lo, hi = 100.0 * m["wilson_ci95"][0], 100.0 * m["wilson_ci95"][1]
        s.append(
            f'  <text x="{al - 7}" y="{cy + 3.5:.1f}" text-anchor="end" font-size="8.5" font-weight="700" fill="#0f172a">{_esc(pred)}</text>'
        )
        s.append(
            f'  <line x1="{sxa(lo):.1f}" y1="{cy:.1f}" x2="{sxa(hi):.1f}" y2="{cy:.1f}" stroke="#1d4ed8" stroke-width="2.4"/>'
        )
        s.append(f'  <circle cx="{sxa(p_pct):.1f}" cy="{cy:.1f}" r="4.5" fill="#1d4ed8"/>')
        s.append(
            f'  <text x="{ar + 6:.1f}" y="{cy + 3.5:.1f}" font-size="8.1" font-weight="700" fill="#1e293b">{p_pct:.1f}% ({m["correct"]}/{m["n"]})</text>'
        )
    s.append(
        f'  <text x="{ax + 14}" y="{ay + ah - 11}" font-size="8.1" fill="#059669">'
        f"Dashed green line = {'corpus-weighted' if cw is not None else 'overall'} precision ({ref_pct:.1f}%).</text>"
    )

    # Panel B: Model Score-Bin Calibration (Human Ground Truth)
    bx, by, bw, bh = 444, 72, 336, 376
    pbox(
        bx,
        by,
        bw,
        bh,
        "B. Human Precision by Model Score Bin",
        "Empirical calibration of BiomedBERT logits",
    )
    bl, br = bx + 50, bx + bw - 20
    bt, bb = by + 64, by + bh - 78

    def syb(pct: float) -> float:
        return bb - (max(0.0, min(100.0, pct)) / 100.0) * (bb - bt)

    for tick in (0, 25, 50, 75, 100):
        ty = syb(float(tick))
        s.append(
            f'  <line x1="{bl}" y1="{ty:.1f}" x2="{br}" y2="{ty:.1f}" stroke="#e2e8f0" stroke-width="1"/>'
        )
        s.append(
            f'  <text x="{bl - 6}" y="{ty + 3:.1f}" text-anchor="end" font-size="8.3" fill="#475569">{tick}%</text>'
        )

    bins = [
        b for b in ("[0.80, 0.90)", "[0.90, 0.95)", "[0.95, 0.99)", "[0.99, 1.00]") if b in by_bin
    ]
    slot_w = (br - bl) / max(len(bins), 1)
    for i, bk in enumerate(bins):
        bm = by_bin[bk]
        cx_b = bl + (i + 0.5) * slot_w
        pct = 100.0 * bm["precision"]
        lo, hi = 100.0 * bm["wilson_ci95"][0], 100.0 * bm["wilson_ci95"][1]
        bar_w = slot_w * 0.46
        s.append(
            f'  <rect x="{cx_b - bar_w / 2:.1f}" y="{syb(pct):.1f}" width="{bar_w:.1f}" '
            f'height="{max(bb - syb(pct), 2.0):.1f}" rx="3" fill="#bfdbfe" stroke="#2563eb" stroke-width="1"/>'
        )
        s.append(
            f'  <line x1="{cx_b:.1f}" y1="{syb(lo):.1f}" x2="{cx_b:.1f}" y2="{syb(hi):.1f}" stroke="#0f172a" stroke-width="1.5"/>'
        )
        s.append(
            f'  <text x="{cx_b:.1f}" y="{max(syb(hi) - 5, bt - 4):.1f}" text-anchor="middle" font-size="8.2" font-weight="700" fill="#1d4ed8">{pct:.1f}%</text>'
        )
        s.append(
            f'  <text x="{cx_b:.1f}" y="{bb + 15}" text-anchor="middle" font-size="7.9" font-weight="600" fill="#1e293b">{_esc(bk)}</text>'
        )
        s.append(
            f'  <text x="{cx_b:.1f}" y="{bb + 28}" text-anchor="middle" font-size="7.6" fill="#64748b">n={bm["n"]}</text>'
        )

    sec_p = result["by_section_tier"].get("primary")
    sec_s = result["by_section_tier"].get("secondary")
    if sec_p and sec_s:
        s.append(
            f'  <text x="{bx + 14}" y="{by + bh - 11}" font-size="8.1" fill="#334155">'
            f"Primary sections: {100 * sec_p['precision']:.1f}% (n={sec_p['n']}) · "
            f"Secondary: {100 * sec_s['precision']:.1f}% (n={sec_s['n']})</text>"
        )

    # Panel C: Error Taxonomy & IAA Summary
    cx0, cy0, cw0, ch0 = 796, 72, 320, 376
    pbox(
        cx0,
        cy0,
        cw0,
        ch0,
        "C. Error Taxonomy & IAA Summary",
        "Primary failure modes among non-CORRECT gold rows",
    )
    el, er = cx0 + 114, cx0 + cw0 - 44
    et, eb = cy0 + 62, cy0 + 244
    err_items = list(errs.items())[:6]
    tot_err = max(sum(errs.values()), 1)
    max_cnt = max((cnt for _, cnt in err_items), default=1)
    step_e = (eb - et) / max(len(err_items), 1)
    for i, (code, cnt) in enumerate(err_items):
        cy_e = et + 14 + i * step_e
        bw_e = max(((cnt / max_cnt) * (er - el)), 3.0)
        s.append(
            f'  <text x="{el - 6}" y="{cy_e + 3.5:.1f}" text-anchor="end" font-size="7.8" font-weight="700" fill="#1e293b">{_esc(code)}</text>'
        )
        s.append(
            f'  <rect x="{el:.1f}" y="{cy_e - 7:.1f}" width="{bw_e:.1f}" height="14" rx="2.5" fill="#dc2626"/>'
        )
        s.append(
            f'  <text x="{el + bw_e + 5:.1f}" y="{cy_e + 3.5:.1f}" font-size="7.9" font-weight="600" fill="#334155">{cnt} ({100 * cnt / tot_err:.0f}%)</text>'
        )

    ry = cy0 + 266
    s.append(
        f'  <rect x="{cx0 + 12}" y="{ry}" width="{cw0 - 24}" height="96" rx="6" fill="#ecfdf5" stroke="#059669" stroke-width="1"/>'
    )
    s.append(
        f'  <text x="{cx0 + 20}" y="{ry + 18}" font-size="9" font-weight="700" fill="#0f172a">Pre-Adjudication Inter-Annotator Agreement</text>'
    )
    s.append(
        f'  <text x="{cx0 + 20}" y="{ry + 37}" font-size="8.2" fill="#065f46">'
        f"4-way unweighted kappa: {iaa['four_way_unweighted']['kappa']:.4f} (obs {100 * iaa['four_way_unweighted']['observed_agreement']:.1f}%)</text>"
    )
    s.append(
        f'  <text x="{cx0 + 20}" y="{ry + 55}" font-size="8.2" fill="#065f46">'
        f"4-way linear-weighted kappa: {iaa['four_way_linear_weighted']['kappa']:.4f}</text>"
    )
    s.append(
        f'  <text x="{cx0 + 20}" y="{ry + 73}" font-size="8.2" fill="#065f46">'
        f"Binary (CORRECT vs error) kappa: {iaa['binary_correct_vs_error']['kappa']:.4f}</text>"
    )
    s.append(
        f'  <text x="{cx0 + 20}" y="{ry + 89}" font-size="7.8" fill="#334155">'
        f"Disagreements: {result['n_disagreements']} / {result['n_shared_items']}</text>"
    )

    s.append("</svg>")
    return "\n".join(s) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_build = sub.add_parser(
        "build",
        help="Run full structural audit and generate blinded N=400 CSV + offline HTML workbench.",
    )
    p_build.add_argument("--db", type=Path, default=DEFAULT_DB_PATH)
    p_build.add_argument("--seed", type=int, default=2026)
    p_build.add_argument("--audit-json", type=Path, default=DEFAULT_AUDIT_JSON)
    p_build.add_argument("--blind-csv", type=Path, default=DEFAULT_BLIND_CSV)
    p_build.add_argument("--key-json", type=Path, default=DEFAULT_KEY_JSON)
    p_build.add_argument("--svg-out", type=Path, default=DEFAULT_SVG)
    p_build.add_argument("--workbench-html", type=Path, default=DEFAULT_WORKBENCH_HTML)

    p_wb = sub.add_parser(
        "build-workbench",
        help="Rebuild the standalone offline HTML annotator & adjudication workbench from the blinded CSV.",
    )
    p_wb.add_argument("--blind-csv", type=Path, default=DEFAULT_BLIND_CSV)
    p_wb.add_argument("--out-html", type=Path, default=DEFAULT_WORKBENCH_HTML)

    p_val = sub.add_parser(
        "validate",
        help="Validate a completed or partial annotator CSV for completeness and label/error consistency (strictly blinded).",
    )
    p_val.add_argument("--csv", type=Path, required=True)
    p_val.add_argument("--blind-csv", type=Path, default=DEFAULT_BLIND_CSV)

    p_score = sub.add_parser("score", help="Score completed Annotator A & Annotator B CSV files.")
    p_score.add_argument("--annotator-a", type=Path, required=True)
    p_score.add_argument("--annotator-b", type=Path, required=True)
    p_score.add_argument("--key-json", type=Path, default=DEFAULT_KEY_JSON)
    p_score.add_argument("--audit-json", type=Path, default=DEFAULT_AUDIT_JSON)
    p_score.add_argument("--adjudicated", type=Path, default=None)
    p_score.add_argument("--out-json", type=Path, default=None)
    p_score.add_argument("--out-md", type=Path, default=None)
    p_score.add_argument("--svg-out", type=Path, default=None)

    args = parser.parse_args()

    if args.cmd == "build":
        audit, blind_rows, key_data = run_structural_extractor_audit(
            db_path=args.db, sample_seed=args.seed
        )
        args.audit_json.parent.mkdir(parents=True, exist_ok=True)
        args.audit_json.write_text(
            json.dumps(audit, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        write_blind_sheet_csv(blind_rows, args.blind_csv)
        args.key_json.write_text(
            json.dumps(key_data, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        svg = render_extractor_audit_svg(audit)
        args.svg_out.parent.mkdir(parents=True, exist_ok=True)
        args.svg_out.write_text(svg, encoding="utf-8")
        build_annotator_workbench_html(args.blind_csv, args.workbench_html)

        cs = audit["corpus_summary"]
        print(
            f"Audited {cs['extractor_edges']:,} edges ({cs['extractor_snippets']:,} snippets) | "
            f"Any indep corrob: {100 * cs['any_independent_corroboration_rate']:.1f}% "
            f"{cs['any_independent_corroboration_ci95']} | "
            f"Primary sections: {100 * cs['primary_section_share']:.1f}% | "
            f"Polarity conflicts: {cs['curated_polarity_conflict_count']}"
        )
        print("Confidence calibration vs. independent corroboration:")
        for bk, bm in audit["confidence_calibration_vs_independent_corroboration"].items():
            print(
                f"  {bk:14s}: n={bm['edges']:5d} | curated={100 * bm['curated_rate']:4.1f}% | "
                f"any_indep={100 * bm['any_independent_rate']:4.1f}% {bm['any_independent_ci95']}"
            )
        print(
            f"Wrote {args.audit_json}, {args.blind_csv} ({len(blind_rows)} rows), "
            f"{args.key_json}, {args.svg_out}, {args.workbench_html}"
        )
    elif args.cmd == "build-workbench":
        html_out = build_annotator_workbench_html(args.blind_csv, args.out_html)
        print(f"Wrote {args.out_html} ({len(html_out):,} chars) from {args.blind_csv}")
    elif args.cmd == "validate":
        report = validate_annotator_csv(args.csv, args.blind_csv)
        print(json.dumps(report, indent=2, allow_nan=False))
        if not report["is_ready_for_scoring"]:
            sys.exit(1)
    elif args.cmd == "score":
        res = score_dual_annotations(
            args.annotator_a,
            args.annotator_b,
            args.key_json,
            adjudicated_csv=args.adjudicated,
            audit_json_path=args.audit_json
            if args.audit_json and args.audit_json.exists()
            else None,
        )
        out_txt = json.dumps(res, indent=2, allow_nan=False) + "\n"
        if args.out_json:
            args.out_json.parent.mkdir(parents=True, exist_ok=True)
            args.out_json.write_text(out_txt, encoding="utf-8")
            print(f"Wrote {args.out_json}")
        else:
            print(out_txt)
        if args.out_md:
            md_txt = render_human_validation_markdown(res)
            args.out_md.parent.mkdir(parents=True, exist_ok=True)
            args.out_md.write_text(md_txt, encoding="utf-8")
            print(f"Wrote {args.out_md}")
        if args.svg_out:
            svg_txt = render_human_validation_svg(res)
            args.svg_out.parent.mkdir(parents=True, exist_ok=True)
            args.svg_out.write_text(svg_txt, encoding="utf-8")
            print(f"Wrote {args.svg_out}")


if __name__ == "__main__":
    main()
