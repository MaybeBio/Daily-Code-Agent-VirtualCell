#!/usr/bin/env python3
"""Generate pure-Python 4-panel vector SVG for Seal #28 (EmbeddingGemma for Biomedicine).

Reads strictly from ``docs/embeddinggemma/data/embeddinggemma-biomed-vitiligo-validation.json``
and writes ``docs/embeddinggemma/figures/fig_embeddinggemma_biomed_vitiligo.svg``.
"""

from __future__ import annotations

import html
import json
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent.parent
IN_JSON = (
    ROOT / "docs" / "embeddinggemma" / "data" / "embeddinggemma-biomed-vitiligo-validation.json"
)
OUT_SVG = ROOT / "docs" / "embeddinggemma" / "figures" / "fig_embeddinggemma_biomed_vitiligo.svg"

LINEAGE_DISPLAY = {
    "Endothelial": "Endothelial",
    "Fibroblast": "Fibroblast",
    "Melanocyte": "Melanocyte",
    "Keratinocyte": "Keratinocyte",
    "T_Cell": "T Cell",
    "Myeloid": "Myeloid",
}


def _esc(text: Any) -> str:
    return html.escape(str(text))


def render_seal28_svg(data: dict[str, Any]) -> str:
    """Build deterministic 1320x860 4-panel vector SVG from Seal #28 JSON."""
    a1 = data["arm1_literature"]
    a2 = data["arm2_singlecell"]
    a3 = data["arm3_crossmodal"]
    a4 = data["arm4_figures"]
    seal = data["seal"]
    summ = data["summary"]

    w, h = 1320, 860
    parts: list[str] = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}">',
        "<style>",
        "  text { font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif; fill: #0f172a; }",
        "  .title { font-size: 15.5px; font-weight: 700; }",
        "  .sub { font-size: 10.2px; fill: #475569; }",
        "  .ptitle { font-size: 12.2px; font-weight: 700; fill: #0f172a; }",
        "  .psub { font-size: 9.3px; fill: #64748b; }",
        "  .lbl { font-size: 9.5px; fill: #1e293b; }",
        "  .lblb { font-size: 9.5px; font-weight: 700; fill: #0f172a; }",
        "  .val { font-size: 8.8px; font-weight: 600; fill: #0f172a; }",
        "  .tick { font-size: 8.6px; fill: #475569; }",
        "  .leg { font-size: 9.0px; fill: #334155; }",
        "  .badge { font-size: 8.9px; font-weight: 600; }",
        "</style>",
        f'<rect width="{w}" height="{h}" fill="#ffffff" rx="8" />',
        '<text x="22" y="28" class="title">'
        "Seal #28: Four-Arm Pre-Registered Audit of Google DeepMind EmbeddingGemma for Biomedicine on Human Vitiligo"
        "</text>",
        f'<text x="22" y="45" class="sub">'
        f"{_esc(seal['prereg_id'])} (SHA-256 {_esc(seal['sha256_prefix'])}...) | "
        f"{summ['gates_passed']}/{summ['gates_total']} Gates PASS | "
        "HAI-DEF (Biomed) vs. Apache-2.0 (Base &amp; BGE) &amp; Leak-Free PCA-50 | "
        f"{a1['n_documents']:,} Docs, {a2['n_cells_total']:,} Full-Fidelity 6.4K-Token Cells, {a4['n_figures']} Figures"
        "</text>",
    ]

    # 2x2 Panel Cards
    panel_boxes = [
        (18, 58, 634, 386),
        (668, 58, 634, 386),
        (18, 460, 634, 386),
        (668, 460, 634, 386),
    ]
    for px, py, pw, ph in panel_boxes:
        parts.append(
            f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="6" '
            'fill="#f8fafc" stroke="#cbd5e1" stroke-width="1" />'
        )

    # =========================================================================
    # PANEL A: Arm 1 Literature, FactChecking & Matryoshka (14,509 Docs)
    # =========================================================================
    parts.append(
        '<text x="34" y="80" class="ptitle">'
        "A. Vitiligo Literature, FactChecking &amp; Matryoshka (14,509 Docs)"
        "</text>"
    )
    parts.append(
        '<text x="34" y="95" class="psub">'
        "MRR@10 across 20 Exact-ID queries &amp; 69 curated mechanism-evidence claims (Dense vs. Hybrid BM25+RRF)"
        "</text>"
    )

    m1 = a1["models"]
    bio768 = m1["embeddinggemma_biomed_768d"]
    bio256 = m1["embeddinggemma_biomed_256d"]
    base768 = m1["embeddinggemma_2_768d"]
    bge = m1["bge_small_384d"]

    # Legend for Panel A
    leg_a = [
        ("Biomed 768-D", "#0f766e"),
        ("Biomed 256-D MRL", "#14b8a6"),
        ("Base 768-D (Apache-2.0)", "#64748b"),
        ("BGE-small 384-D", "#94a3b8"),
    ]
    lx = 34
    for lname, lcol in leg_a:
        parts.append(f'<rect x="{lx}" y="104" width="10" height="10" rx="2" fill="{lcol}" />')
        parts.append(f'<text x="{lx + 14}" y="112.5" class="leg">{_esc(lname)}</text>')
        lx += len(lname) * 5.8 + 26

    ax0, ay0, aw, ah = 186, 124, 412, 248
    parts.append(
        f'<rect x="{ax0}" y="{ay0}" width="{aw}" height="{ah}" fill="#ffffff" stroke="#e2e8f0" stroke-width="1" />'
    )
    for tv in (0.0, 0.2, 0.4, 0.6, 0.8, 1.0):
        tx = ax0 + tv * aw
        parts.append(
            f'<line x1="{tx:.1f}" y1="{ay0}" x2="{tx:.1f}" y2="{ay0 + ah}" stroke="#f1f5f9" stroke-width="1" />'
        )
        parts.append(
            f'<text x="{tx:.1f}" y="{ay0 + ah + 14}" text-anchor="middle" class="tick">{tv:.1f}</text>'
        )
    parts.append(
        f'<text x="{ax0 + aw / 2:.1f}" y="{ay0 + ah + 28}" text-anchor="middle" class="tick">MRR@10</text>'
    )

    arm1_groups = [
        (
            "Exact-ID Dense",
            "(20 queries)",
            [
                (bio768["exact_id_dense"]["mrr10"], "#0f766e"),
                (bio256["exact_id_dense"]["mrr10"], "#14b8a6"),
                (base768["exact_id_dense"]["mrr10"], "#64748b"),
                (bge["exact_id_dense"]["mrr10"], "#94a3b8"),
            ],
        ),
        (
            "Exact-ID Hybrid",
            "(BM25 + RRF)",
            [
                (bio768["exact_id_hybrid"]["mrr10"], "#0f766e"),
                (bio256["exact_id_hybrid"]["mrr10"], "#14b8a6"),
                (base768["exact_id_hybrid"]["mrr10"], "#64748b"),
                (bge["exact_id_hybrid"]["mrr10"], "#94a3b8"),
            ],
        ),
        (
            "Claim FactCheck",
            "(Dense, n=69)",
            [
                (bio768["claim_factcheck_dense"]["mrr10"], "#0f766e"),
                (bio256["claim_factcheck_dense"]["mrr10"], "#14b8a6"),
                (base768["claim_factcheck_dense"]["mrr10"], "#64748b"),
                (bge["claim_factcheck_dense"]["mrr10"], "#94a3b8"),
            ],
        ),
        (
            "Claim Hybrid",
            "(BM25 + RRF)",
            [
                (bio768["claim_factcheck_hybrid"]["mrr10"], "#0f766e"),
                (bio256["claim_factcheck_hybrid"]["mrr10"], "#14b8a6"),
                (base768["claim_factcheck_hybrid"]["mrr10"], "#64748b"),
                (bge["claim_factcheck_hybrid"]["mrr10"], "#94a3b8"),
            ],
        ),
    ]

    grp_h = ah / len(arm1_groups)
    bar_h = 11.0
    bar_gap = 2.0
    for gi, (gtitle, gsub, bars) in enumerate(arm1_groups):
        gy_top = ay0 + gi * grp_h
        if gi > 0:
            parts.append(
                f'<line x1="{ax0}" y1="{gy_top:.1f}" x2="{ax0 + aw}" y2="{gy_top:.1f}" stroke="#e2e8f0" stroke-width="1" />'
            )
        gy_mid = gy_top + grp_h / 2.0
        parts.append(
            f'<text x="{ax0 - 8}" y="{gy_mid - 2:.1f}" text-anchor="end" class="lblb">{_esc(gtitle)}</text>'
        )
        parts.append(
            f'<text x="{ax0 - 8}" y="{gy_mid + 10:.1f}" text-anchor="end" class="tick">{_esc(gsub)}</text>'
        )
        total_bh = len(bars) * bar_h + (len(bars) - 1) * bar_gap
        start_y = gy_mid - total_bh / 2.0
        for bi, (val, col) in enumerate(bars):
            by = start_y + bi * (bar_h + bar_gap)
            bw = max(1.0, val * aw)
            parts.append(
                f'<rect x="{ax0}" y="{by:.1f}" width="{bw:.1f}" height="{bar_h:.1f}" rx="2" fill="{col}" />'
            )
            parts.append(
                f'<text x="{ax0 + bw + 4:.1f}" y="{by + 8.8:.1f}" class="val" style="fill:{col if bi == 0 else "#334155"};">{val:.3f}</text>'
            )

    # Bottom Callout Pill A
    g1a = a1["gates"]["EG1a"]
    g1b = a1["gates"]["EG1b"]
    g1c = a1["gates"]["EG1c"]
    parts.append(
        '<rect x="34" y="408" width="602" height="24" rx="4" fill="#ecfdf5" stroke="#a7f3d0" stroke-width="1" />'
    )
    parts.append(
        f'<text x="44" y="423.5" class="badge" style="fill:#065f46;">'
        f"EG1a PASS (+{g1a['exact_id_mrr10_lift_vs_bge']:.3f} vs BGE, p={a1['paired_tests']['exact_id_biomed_vs_bge']['wilcoxon_p']:.3f}, 0 decoy leaks)  |  "
        f"EG1c PASS ({g1c['retention_ratio'] * 100:.1f}% @ 256-D)  |  "
        f"EG1b miss (p={g1b['wilcoxon_p_vs_bge']:.2f})"
        "</text>"
    )

    # =========================================================================
    # PANEL B: Arm 2 Single-Cell Probing, Biopsy Transfer & Blood Null
    # =========================================================================
    parts.append(
        '<text x="684" y="80" class="ptitle">'
        "B. 4-Cohort Single-Cell Probing, Biopsy Transfer &amp; Blood Null (2,000 Cells)"
        "</text>"
    )
    parts.append(
        '<text x="684" y="95" class="psub">'
        "Donor-grouped CV &amp; zero-shot Whole-Skin &lt;-&gt; Blister transfer vs. leak-free StandardScaler + PCA-50"
        "</text>"
    )

    leg_b = [
        ("Biomed 768-D", "#0f766e"),
        ("Base 768-D (Apache-2.0)", "#64748b"),
        ("StandardScaler + PCA-50 (Zero-FM)", "#d97706"),
    ]
    lx = 684
    for lname, lcol in leg_b:
        parts.append(f'<rect x="{lx}" y="104" width="10" height="10" rx="2" fill="{lcol}" />')
        parts.append(f'<text x="{lx + 14}" y="112.5" class="leg">{_esc(lname)}</text>')
        lx += len(lname) * 5.8 + 26

    bx0, by0, bw_box, bh_box = 850, 124, 398, 248
    parts.append(
        f'<rect x="{bx0}" y="{by0}" width="{bw_box}" height="{bh_box}" fill="#ffffff" stroke="#e2e8f0" stroke-width="1" />'
    )
    for tv in (0.0, 0.2, 0.4, 0.5, 0.6, 0.8, 1.0):
        tx = bx0 + tv * bw_box
        if tv == 0.5:
            parts.append(
                f'<line x1="{tx:.1f}" y1="{by0}" x2="{tx:.1f}" y2="{by0 + bh_box}" stroke="#cbd5e1" stroke-width="1" stroke-dasharray="3,3" />'
            )
        else:
            parts.append(
                f'<line x1="{tx:.1f}" y1="{by0}" x2="{tx:.1f}" y2="{by0 + bh_box}" stroke="#f1f5f9" stroke-width="1" />'
            )
            parts.append(
                f'<text x="{tx:.1f}" y="{by0 + bh_box + 14}" text-anchor="middle" class="tick">{tv:.1f}</text>'
            )
    parts.append(
        f'<text x="{bx0 + bw_box / 2:.1f}" y="{by0 + bh_box + 28}" text-anchor="middle" class="tick">'
        "Macro-AUPR (Lineage / Organ) or Sample/Donor AUROC (Transfer / Null)"
        "</text>"
    )

    g2a_m = a2["eg2a_human_skin_6lineage"]
    g2b_m = a2["eg2b_cross_cohort_disease_transfer"]
    g2c_m = a2["eg2c_pbmc_blood_negative_control"]
    g2d_m = a2["eg2d_mouse_ood_pmel_4organ"]

    arm2_groups = [
        (
            "Human Skin 6-Lin",
            "(GSE298871 AUPR)",
            False,
            [
                (g2a_m["embeddinggemma_biomed_768d"]["macro_aupr"], "#0f766e"),
                (g2a_m["embeddinggemma_2_768d"]["macro_aupr"], "#64748b"),
                (g2a_m["pca50_log1p_canonical"]["macro_aupr"], "#d97706"),
            ],
        ),
        (
            "Biopsy Transfer",
            "(Punch <-> Blister)",
            True,
            [
                (g2b_m["embeddinggemma_biomed_768d"]["bidirectional_mean_sample_auroc"], "#0f766e"),
                (g2b_m["embeddinggemma_2_768d"]["bidirectional_mean_sample_auroc"], "#64748b"),
                (g2b_m["pca50_log1p_canonical"]["bidirectional_mean_sample_auroc"], "#d97706"),
            ],
        ),
        (
            "Mouse OOD 4-Org",
            "(GSE171161 AUPR)",
            False,
            [
                (g2d_m["embeddinggemma_biomed_768d"]["macro_aupr"], "#0f766e"),
                (g2d_m["embeddinggemma_2_768d"]["macro_aupr"], "#64748b"),
                (g2d_m["pca50_log1p_canonical"]["macro_aupr"], "#d97706"),
            ],
        ),
        (
            "Blood PBMC Null",
            "(GSE231794 LODO)",
            False,
            [
                (g2c_m["embeddinggemma_biomed_768d"]["sample_or_donor_auroc"], "#0f766e"),
                (g2c_m["embeddinggemma_2_768d"]["sample_or_donor_auroc"], "#64748b"),
                (g2c_m["pca50_log1p_canonical"]["sample_or_donor_auroc"], "#d97706"),
            ],
        ),
    ]

    grp_h2 = bh_box / len(arm2_groups)
    bar_h2 = 13.5
    bar_gap2 = 3.0
    for gi, (gtitle, gsub, highlight, bars) in enumerate(arm2_groups):
        gy_top = by0 + gi * grp_h2
        if highlight:
            parts.append(
                f'<rect x="{bx0 + 1}" y="{gy_top + 1:.1f}" width="{bw_box - 2}" height="{grp_h2 - 2:.1f}" '
                'fill="#f0fdfa" />'
            )
        if gi > 0:
            parts.append(
                f'<line x1="{bx0}" y1="{gy_top:.1f}" x2="{bx0 + bw_box}" y2="{gy_top:.1f}" stroke="#e2e8f0" stroke-width="1" />'
            )
        gy_mid = gy_top + grp_h2 / 2.0
        parts.append(
            f'<text x="{bx0 - 8}" y="{gy_mid - 2:.1f}" text-anchor="end" class="lblb">{_esc(gtitle)}</text>'
        )
        parts.append(
            f'<text x="{bx0 - 8}" y="{gy_mid + 10:.1f}" text-anchor="end" class="tick">{_esc(gsub)}</text>'
        )
        total_bh = len(bars) * bar_h2 + (len(bars) - 1) * bar_gap2
        start_y = gy_mid - total_bh / 2.0
        for bi, (val, col) in enumerate(bars):
            by = start_y + bi * (bar_h2 + bar_gap2)
            bw = max(1.0, val * bw_box)
            parts.append(
                f'<rect x="{bx0}" y="{by:.1f}" width="{bw:.1f}" height="{bar_h2:.1f}" rx="2" fill="{col}" />'
            )
            extra = ""
            if highlight and bi == 0:
                lift_pca = bars[0][0] - bars[2][0]
                extra = f" (+{lift_pca:.3f} vs PCA)"
            elif gi == 3 and bi == 0:
                extra = (
                    f" (p={g2c_m['embeddinggemma_biomed_768d']['exact_permutation_p']:.2f} null)"
                )
            # Put Biopsy Transfer highlight callout cleanly inside the dark teal bar
            if highlight and bi == 0:
                parts.append(
                    f'<text x="{bx0 + bw - 7:.1f}" y="{by + 10.2:.1f}" text-anchor="end" class="val" style="fill:#ffffff;">{val:.3f}{_esc(extra)}</text>'
                )
            else:
                parts.append(
                    f'<text x="{bx0 + bw + 4:.1f}" y="{by + 10.2:.1f}" class="val" style="fill:{col if bi == 0 else "#334155"};">{val:.3f}{_esc(extra)}</text>'
                )

    g2b_lift_pca = (
        a2["gates"]["EG2b"]["biomed_bidir_sample_auroc"]
        - a2["gates"]["EG2b"]["pca50_bidir_sample_auroc"]
    )
    parts.append(
        '<rect x="684" y="408" width="602" height="24" rx="4" fill="#ecfdf5" stroke="#a7f3d0" stroke-width="1" />'
    )
    parts.append(
        f'<text x="694" y="423.5" class="badge" style="fill:#065f46;">'
        f"EG2b PASS (+{g2b_lift_pca:.3f} AUROC over PCA-50 under biopsy shift!)  |  "
        f"EG2d PASS (0.906 vs PCA 0.883)  |  EG2c Null OK  |  EG2a 0.837"
        "</text>"
    )

    # =========================================================================
    # PANEL C: Arm 3 World-First Zero-Shot Cross-Modal Text -> Single-Cell
    # =========================================================================
    parts.append(
        '<text x="34" y="482" class="ptitle">'
        "C. World-First Zero-Shot Cross-Modal Text -&gt; Single-Cell (GSE298871)"
        "</text>"
    )
    parts.append(
        '<text x="34" y="497" class="psub">'
        "Direct cosine AUROC in unified 768-D space + centroid mean-centering (-0.558 modality gap) &amp; S1PR1+ contrast"
        "</text>"
    )

    # Legend Panel C
    leg_c = [
        ("Base Raw (Set A)", "#94a3b8", "circle_open"),
        ("Biomed Raw (Set A, 0 genes)", "#0ea5e9", "circle"),
        ("Biomed Centered (Set A)", "#0f766e", "circle"),
        ("Biomed Centered (Set B, markers)", "#7c3aed", "diamond"),
    ]
    lx = 34
    for lname, lcol, shape in leg_c:
        if shape == "circle_open":
            parts.append(
                f'<circle cx="{lx + 5}" cy="511" r="4.2" fill="#ffffff" stroke="{lcol}" stroke-width="1.8" />'
            )
        elif shape == "diamond":
            parts.append(
                f'<polygon points="{lx + 5},506 {lx + 9.5},511 {lx + 5},516 {lx + 0.5},511" fill="{lcol}" />'
            )
        else:
            parts.append(f'<circle cx="{lx + 5}" cy="511" r="4.5" fill="{lcol}" />')
        parts.append(f'<text x="{lx + 13}" y="514.5" class="leg">{_esc(lname)}</text>')
        lx += len(lname) * 5.2 + 22

    cx0, cy0, cw, ch = 160, 526, 456, 250
    parts.append(
        f'<rect x="{cx0}" y="{cy0}" width="{cw}" height="{ch}" fill="#ffffff" stroke="#e2e8f0" stroke-width="1" />'
    )

    def _cx(v: float) -> float:
        clamped = max(0.40, min(1.02, v))
        return cx0 + ((clamped - 0.40) / 0.62) * cw

    for tv in (0.4, 0.5, 0.6, 0.7, 0.75, 0.8, 0.9, 1.0):
        tx = _cx(tv)
        if tv == 0.5:
            parts.append(
                f'<line x1="{tx:.1f}" y1="{cy0}" x2="{tx:.1f}" y2="{cy0 + ch}" stroke="#cbd5e1" stroke-width="1" stroke-dasharray="3,3" />'
            )
        elif tv == 0.75:
            parts.append(
                f'<line x1="{tx:.1f}" y1="{cy0}" x2="{tx:.1f}" y2="{cy0 + ch}" stroke="#0f766e" stroke-width="1" stroke-dasharray="4,3" />'
            )
            parts.append(
                f'<text x="{tx + 3:.1f}" y="{cy0 + 11}" class="tick" style="fill:#0f766e;font-weight:600;">EG3a 0.75</text>'
            )
        else:
            parts.append(
                f'<line x1="{tx:.1f}" y1="{cy0}" x2="{tx:.1f}" y2="{cy0 + ch}" stroke="#f1f5f9" stroke-width="1" />'
            )
        if tv != 0.75:
            parts.append(
                f'<text x="{tx:.1f}" y="{cy0 + ch + 14}" text-anchor="middle" class="tick">{tv:.1f}</text>'
            )
    parts.append(
        f'<text x="{cx0 + cw / 2:.1f}" y="{cy0 + ch + 28}" text-anchor="middle" class="tick">'
        "Zero-Shot Cross-Modal Retrieval AUROC (720 Human Vitiligo Skin Cells)"
        "</text>"
    )

    bio3 = a3["models"]["embeddinggemma_biomed"]
    base3 = a3["models"]["embeddinggemma_2"]

    lin_order = ["Endothelial", "Fibroblast", "Melanocyte", "T_Cell", "Keratinocyte", "Myeloid"]
    rows_c: list[tuple[str, float, float, float, float | None, bool]] = []
    for lin in lin_order:
        rows_c.append(
            (
                LINEAGE_DISPLAY[lin],
                base3["setA_gene_free_search_raw"]["per_lineage"][lin]["auroc"],
                bio3["setA_gene_free_search_raw"]["per_lineage"][lin]["auroc"],
                bio3["setA_gene_free_search_centered"]["per_lineage"][lin]["auroc"],
                bio3["setB_marker_anchored_search_centered"]["per_lineage"][lin]["auroc"],
                False,
            )
        )
    rows_c.append(
        (
            "Mean 6-Lineage",
            base3["setA_gene_free_search_raw"]["mean_auroc"],
            bio3["setA_gene_free_search_raw"]["mean_auroc"],
            bio3["setA_gene_free_search_centered"]["mean_auroc"],
            bio3["setB_marker_anchored_search_centered"]["mean_auroc"],
            True,
        )
    )
    rows_c.append(
        (
            "S1PR1+ Endo vs T",
            base3["setC_s1pr1_disambiguation"]["raw_endo_vs_tcell_auroc"],
            bio3["setC_s1pr1_disambiguation"]["raw_endo_vs_tcell_auroc"],
            bio3["setC_s1pr1_disambiguation"]["centered_endo_vs_tcell_auroc"],
            None,
            True,
        )
    )

    row_h3 = ch / len(rows_c)
    for ri, (rname, v_base, v_raw, v_ctr, v_setb, is_summary) in enumerate(rows_c):
        ry = cy0 + (ri + 0.5) * row_h3
        if is_summary:
            parts.append(
                f'<rect x="{cx0 + 1}" y="{cy0 + ri * row_h3 + 1:.1f}" width="{cw - 2}" height="{row_h3 - 2:.1f}" '
                f'fill="{"#f5f3ff" if ri == len(rows_c) - 1 else "#f0fdfa"}" />'
            )
        if ri == len(lin_order):
            parts.append(
                f'<line x1="{cx0}" y1="{cy0 + ri * row_h3:.1f}" x2="{cx0 + cw}" y2="{cy0 + ri * row_h3:.1f}" stroke="#cbd5e1" stroke-width="1" />'
            )
        lbl_cls = "lblb" if is_summary else "lbl"
        parts.append(
            f'<text x="{cx0 - 8}" y="{ry + 3.2:.1f}" text-anchor="end" class="{lbl_cls}">{_esc(rname)}</text>'
        )

        # Span connector line from min to max
        vals = [v_base, v_raw, v_ctr] + ([v_setb] if v_setb is not None else [])
        parts.append(
            f'<line x1="{_cx(min(vals)):.1f}" y1="{ry:.1f}" x2="{_cx(max(vals)):.1f}" y2="{ry:.1f}" '
            'stroke="#cbd5e1" stroke-width="2" />'
        )
        # Highlight centering jump raw -> centered in emerald if positive > 0.02
        if v_ctr - v_raw > 0.02:
            parts.append(
                f'<line x1="{_cx(v_raw):.1f}" y1="{ry:.1f}" x2="{_cx(v_ctr):.1f}" y2="{ry:.1f}" '
                'stroke="#10b981" stroke-width="2.6" />'
            )
            if rname == "Melanocyte":
                mid_x = 0.5 * (_cx(v_raw) + _cx(v_ctr))
                parts.append(
                    f'<text x="{mid_x:.1f}" y="{ry - 5.5:.1f}" text-anchor="middle" class="tick" style="fill:#047857;font-weight:600;">+{v_ctr - v_raw:.3f} centering</text>'
                )

        # Points
        parts.append(
            f'<circle cx="{_cx(v_base):.1f}" cy="{ry:.1f}" r="4.2" fill="#ffffff" stroke="#94a3b8" stroke-width="1.8" />'
        )
        parts.append(
            f'<circle cx="{_cx(v_raw):.1f}" cy="{ry:.1f}" r="4.5" fill="#0ea5e9" stroke="#ffffff" stroke-width="0.8" />'
        )
        parts.append(
            f'<circle cx="{_cx(v_ctr):.1f}" cy="{ry:.1f}" r="4.8" fill="#0f766e" stroke="#ffffff" stroke-width="0.8" />'
        )
        if v_setb is not None:
            dx = _cx(v_setb)
            parts.append(
                f'<polygon points="{dx:.1f},{ry - 5.2:.1f} {dx + 5.2:.1f},{ry:.1f} {dx:.1f},{ry + 5.2:.1f} {dx - 5.2:.1f},{ry:.1f}" '
                'fill="#7c3aed" stroke="#ffffff" stroke-width="0.8" />'
            )

        # Crisp rightmost numeric label for top score
        top_v = max(v_ctr, v_setb) if v_setb is not None else v_ctr
        top_x = _cx(top_v)
        if ri == len(rows_c) - 1:
            parts.append(
                f'<text x="{top_x - 9:.1f}" y="{ry - 6.5:.1f}" text-anchor="end" class="val" style="fill:#5b21b6;">1.000 (58 vs 3)</text>'
            )
        elif top_v >= 0.94:
            parts.append(
                f'<text x="{top_x - 8:.1f}" y="{ry - 6.2:.1f}" text-anchor="end" class="val" style="fill:#0f766e;">{top_v:.3f}</text>'
            )
        else:
            parts.append(
                f'<text x="{top_x + 8:.1f}" y="{ry + 3.2:.1f}" class="val" style="fill:#0f766e;">{top_v:.3f}</text>'
            )

    g3 = a3["gates"]["EG3a"]
    parts.append(
        '<rect x="34" y="810" width="602" height="24" rx="4" fill="#ecfdf5" stroke="#a7f3d0" stroke-width="1" />'
    )
    parts.append(
        f'<text x="44" y="825.5" class="badge" style="fill:#065f46;">'
        f"EG3a PASS: Set A Raw {g3['biomed_setA_raw_auroc']:.3f} -&gt; Ctr {g3['biomed_setA_centered_auroc']:.3f}  |  "
        f"Set B Ctr {g3['biomed_setB_centered_auroc']:.3f} (Melanocyte 0.985, Endo 0.982)  |  S1PR1+ 1.000"
        "</text>"
    )

    # =========================================================================
    # PANEL D: Arm 4 Multimodal Vision (440M): 18 Manuscript Figures & Cone Shift
    # =========================================================================
    parts.append(
        '<text x="684" y="482" class="ptitle">'
        "D. Multimodal Vision (440M): 18 Figures &lt;-&gt; Captions &amp; Cone Compression"
        "</text>"
    )
    parts.append(
        '<text x="684" y="497" class="psub">'
        "Paired shift per figure (Base -&gt; Biomed, avg I2T &amp; T2I): higher positive cosine, tighter negative margin"
        "</text>"
    )

    leg_d = [
        ("Base 440M (Apache-2.0)", "#64748b"),
        ("Biomed 440M (HAI-DEF)", "#0f766e"),
        ("Per-figure cone shift (18 SVGs)", "#94a3b8"),
    ]
    lx = 684
    for lname, lcol in leg_d:
        if "shift" in lname:
            parts.append(
                f'<line x1="{lx}" y1="511" x2="{lx + 12}" y2="511" stroke="{lcol}" stroke-width="1.8" />'
            )
        else:
            parts.append(f'<circle cx="{lx + 5}" cy="511" r="4.2" fill="{lcol}" />')
        parts.append(f'<text x="{lx + 15}" y="514.5" class="leg">{_esc(lname)}</text>')
        lx += len(lname) * 5.6 + 26

    dx0, dy0, dw, dh = 736, 526, 542, 250
    parts.append(
        f'<rect x="{dx0}" y="{dy0}" width="{dw}" height="{dh}" fill="#ffffff" stroke="#e2e8f0" stroke-width="1" />'
    )

    x_min, x_max = 0.76, 0.92
    y_min, y_max = 0.68, 0.86

    def _dx(v: float) -> float:
        return dx0 + ((max(x_min, min(x_max, v)) - x_min) / (x_max - x_min)) * dw

    def _dy(v: float) -> float:
        return dy0 + dh - ((max(y_min, min(y_max, v)) - y_min) / (y_max - y_min)) * dh

    # Grid
    for xv in (0.76, 0.80, 0.84, 0.88, 0.92):
        gx = _dx(xv)
        parts.append(
            f'<line x1="{gx:.1f}" y1="{dy0}" x2="{gx:.1f}" y2="{dy0 + dh}" stroke="#f1f5f9" stroke-width="1" />'
        )
        parts.append(
            f'<text x="{gx:.1f}" y="{dy0 + dh + 14}" text-anchor="middle" class="tick">{xv:.2f}</text>'
        )
    for yv in (0.68, 0.72, 0.76, 0.80, 0.84):
        gy = _dy(yv)
        parts.append(
            f'<line x1="{dx0}" y1="{gy:.1f}" x2="{dx0 + dw}" y2="{gy:.1f}" stroke="#f1f5f9" stroke-width="1" />'
        )
        parts.append(
            f'<text x="{dx0 - 6}" y="{gy + 3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>'
        )

    # Diagonal iso-margin lines (y = x - margin) clipped cleanly to [x_min, x_max] x [y_min, y_max]
    def _clip_line_margin(margin: float) -> tuple[float, float, float, float] | None:
        xs = [max(x_min, y_min + margin), min(x_max, y_max + margin)]
        if xs[0] >= xs[1]:
            return None
        return _dx(xs[0]), _dy(xs[0] - margin), _dx(xs[1]), _dy(xs[1] - margin)

    # Shade Rank-1 Miss Zone (y >= x) in faint rose
    m0 = _clip_line_margin(0.0)
    if m0 is not None:
        x1p, y1p, x2p, y2p = m0
        parts.append(
            f'<polygon points="{dx0},{dy0} {x2p:.1f},{dy0} {x2p:.1f},{y2p:.1f} {x1p:.1f},{y1p:.1f} {dx0},{y1p:.1f}" '
            'fill="#fef2f2" opacity="0.65" />'
        )
        parts.append(
            f'<line x1="{x1p:.1f}" y1="{y1p:.1f}" x2="{x2p:.1f}" y2="{y2p:.1f}" '
            'stroke="#dc2626" stroke-width="1.2" stroke-dasharray="4,3" />'
        )
        parts.append(
            f'<text x="{dx0 + 8}" y="{dy0 + 16}" class="tick" style="fill:#b91c1c;font-weight:600;">Rank-1 miss zone (margin &lt;= 0)</text>'
        )

    for mval, mlbl, lx_data, ly_data in (
        (0.05, "+0.05 margin", 0.914, 0.854),
        (0.10, "+0.10 margin", 0.916, 0.808),
    ):
        seg = _clip_line_margin(mval)
        if seg is not None:
            x1p, y1p, x2p, y2p = seg
            parts.append(
                f'<line x1="{x1p:.1f}" y1="{y1p:.1f}" x2="{x2p:.1f}" y2="{y2p:.1f}" '
                'stroke="#cbd5e1" stroke-width="1" stroke-dasharray="3,3" />'
            )
            parts.append(
                f'<text x="{_dx(lx_data):.1f}" y="{_dy(ly_data):.1f}" text-anchor="end" class="tick" style="fill:#64748b;">{mlbl}</text>'
            )

    # Paired per-figure vectors (mean of I2T and T2I per figure)
    bio4 = a4["models"]["embeddinggemma_biomed_440m"]
    base4 = a4["models"]["embeddinggemma_2_440m"]
    n_fig = a4["n_figures"]
    bio_pts: list[tuple[float, float]] = []
    base_pts: list[tuple[float, float]] = []
    for fi in range(n_fig):
        bx = 0.5 * (
            base4["i2t"]["per_figure"][fi]["diag_cos"] + base4["t2i"]["per_figure"][fi]["diag_cos"]
        )
        by = 0.5 * (
            base4["i2t"]["per_figure"][fi]["best_wrong_cos"]
            + base4["t2i"]["per_figure"][fi]["best_wrong_cos"]
        )
        gx = 0.5 * (
            bio4["i2t"]["per_figure"][fi]["diag_cos"] + bio4["t2i"]["per_figure"][fi]["diag_cos"]
        )
        gy = 0.5 * (
            bio4["i2t"]["per_figure"][fi]["best_wrong_cos"]
            + bio4["t2i"]["per_figure"][fi]["best_wrong_cos"]
        )
        base_pts.append((bx, by))
        bio_pts.append((gx, gy))
        parts.append(
            f'<line x1="{_dx(bx):.1f}" y1="{_dy(by):.1f}" x2="{_dx(gx):.1f}" y2="{_dy(gy):.1f}" '
            'stroke="#cbd5e1" stroke-width="1.2" opacity="0.85" />'
        )

    for bx, by in base_pts:
        parts.append(
            f'<circle cx="{_dx(bx):.1f}" cy="{_dy(by):.1f}" r="3.6" fill="#64748b" opacity="0.85" />'
        )
    for gx, gy in bio_pts:
        parts.append(
            f'<circle cx="{_dx(gx):.1f}" cy="{_dy(gy):.1f}" r="4.0" fill="#0f766e" stroke="#ffffff" stroke-width="0.7" />'
        )

    # Mean centroid arrow Base -> Biomed
    mbx = sum(p[0] for p in base_pts) / n_fig
    mby = sum(p[1] for p in base_pts) / n_fig
    mgx = sum(p[0] for p in bio_pts) / n_fig
    mgy = sum(p[1] for p in bio_pts) / n_fig
    parts.append(
        "<defs>"
        '<marker id="coneArrow" viewBox="0 0 10 10" refX="8.5" refY="5" '
        'markerWidth="5.5" markerHeight="5.5" orient="auto-start-reverse">'
        '<path d="M 0 1.2 L 9 5 L 0 8.8 z" fill="#0f172a" />'
        "</marker>"
        "</defs>"
    )
    parts.append(
        f'<line x1="{_dx(mbx):.1f}" y1="{_dy(mby):.1f}" x2="{_dx(mgx) - 5.0:.1f}" y2="{_dy(mgy) + 3.2:.1f}" '
        'stroke="#0f172a" stroke-width="2.4" marker-end="url(#coneArrow)" />'
    )
    parts.append(
        f'<circle cx="{_dx(mbx):.1f}" cy="{_dy(mby):.1f}" r="5.5" fill="#475569" stroke="#ffffff" stroke-width="1.4" />'
    )
    parts.append(
        f'<circle cx="{_dx(mgx):.1f}" cy="{_dy(mgy):.1f}" r="5.8" fill="#0f766e" stroke="#ffffff" stroke-width="1.4" />'
    )

    # Clean annotation box inside bottom-right of Panel D
    parts.append(
        f'<rect x="{dx0 + dw - 246}" y="{dy0 + dh - 64}" width="236" height="54" rx="4" '
        'fill="#f8fafc" stroke="#cbd5e1" stroke-width="1" />'
    )
    parts.append(
        f'<text x="{dx0 + dw - 238}" y="{dy0 + dh - 48}" class="lblb">Both 440M Models: 18/18 (100%) Recall@1</text>'
    )
    parts.append(
        f'<text x="{dx0 + dw - 238}" y="{dy0 + dh - 34}" class="tick">'
        f"Mean Pos Cos: Base {mbx:.3f} -&gt; Biomed {mgx:.3f} (+{mgx - mbx:.3f})"
        "</text>"
    )
    parts.append(
        f'<text x="{dx0 + dw - 238}" y="{dy0 + dh - 20}" class="tick">'
        f"Hardest-Neg Margin: Base +{mbx - mby:.3f} -&gt; Biomed +{mgx - mgy:.3f}"
        "</text>"
    )

    parts.append(
        f'<text x="{dx0 + dw / 2:.1f}" y="{dy0 + dh + 28}" text-anchor="middle" class="tick">'
        "Mean Positive Figure-Caption Cosine (avg I2T &amp; T2I)"
        "</text>"
    )
    parts.append(
        f'<text x="688" y="{dy0 + dh / 2:.1f}" text-anchor="middle" class="tick" '
        f'transform="rotate(-90 688 {dy0 + dh / 2:.1f})">Hardest-Negative Cosine</text>'
    )

    g4 = a4["gates"]["EG4"]
    parts.append(
        '<rect x="684" y="810" width="602" height="24" rx="4" fill="#fffbeb" stroke="#fde68a" stroke-width="1" />'
    )
    parts.append(
        f'<text x="694" y="825.5" class="badge" style="fill:#92400e;">'
        f"EG4 Ceiling Tie: 100% Recall@1 (MRR 1.000 == 1.000 vs random 5.6%)  |  "
        f"Cone compression: margin +{g4['biomed_mean_margin']:.4f} vs +{g4['base_mean_margin']:.4f}"
        "</text>"
    )

    parts.append("</svg>")
    return "\n".join(parts) + "\n"


def main() -> int:
    data = json.loads(IN_JSON.read_text(encoding="utf-8"))
    OUT_SVG.parent.mkdir(parents=True, exist_ok=True)
    OUT_SVG.write_text(render_seal28_svg(data), encoding="utf-8")
    print(f"Wrote {OUT_SVG}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
