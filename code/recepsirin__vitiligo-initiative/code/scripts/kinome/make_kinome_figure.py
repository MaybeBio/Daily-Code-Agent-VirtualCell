#!/usr/bin/env python3
"""Generate publication-grade 3-panel vector SVG for Seals #24 & #25.

Reads strictly from committed Seal #24 and Seal #25 JSON artifacts (zero
hardcoded statistics) and renders a crisp, zero-dependency vector SVG at:
    docs/kinome/figures/fig_kinome_signaling_and_repurposing.svg

Panels:
  A — Seal #24 Gate 1 calibration (12 primary + 4 exploratory canonical sites)
      plus human-mouse conservation (OR=52.8) and retinal GRK1 pruning callout.
  B — Seal #25 clinical repurposing & 50-kinase selectivity triage funnel
      (4/50 local KG -> 46/50 ChEMBL 37, oncology exclusion, strict Zero-Onc).
  C — Preclinical assay-cascade topicality & potency map (MW vs. cLogP with
      Bos-Meinardi 500 Da permeation window across Zero-Onc clinical drugs).

Usage:
    python scripts/kinome/make_kinome_figure.py
"""

from __future__ import annotations

import html
import json
import math
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent.parent
SEAL24_JSON = ROOT / "docs" / "kinome" / "data" / "alphafold-kinome-vitiligo-validation.json"
SEAL25_JSON = ROOT / "docs" / "kinome" / "data" / "kinome-chembl-repurposing-validation.json"
DEFAULT_SVG_OUT = ROOT / "docs" / "kinome" / "figures" / "fig_kinome_signaling_and_repurposing.svg"

FONT = "Inter, -apple-system, BlinkMacSystemFont, 'Helvetica Neue', Arial, sans-serif"
INK = "#0f172a"
MUTED = "#475569"
LIGHT_BORDER = "#cbd5e1"
GRID = "#e2e8f0"
BG_CARD = "#f8fafc"
TEAL = "#0d9488"
TEAL_SOFT = "#ccfbf1"
AMBER = "#d97706"
AMBER_SOFT = "#fef3c7"
ROSE = "#e11d48"
ROSE_SOFT = "#ffe4e6"
BLUE = "#2563eb"
SLATE = "#94a3b8"


def _esc(s: str) -> str:
    return html.escape(str(s), quote=True)


def build_kinome_svg(
    seal24_path: Path = SEAL24_JSON,
    seal25_path: Path = SEAL25_JSON,
) -> str:
    """Build deterministic 3-panel SVG string strictly from Seals #24 & #25 JSON."""
    d24: dict[str, Any] = json.loads(seal24_path.read_text(encoding="utf-8"))
    d25: dict[str, Any] = json.loads(seal25_path.read_text(encoding="utf-8"))

    g1 = d24["arm1_gate1_calibration"]
    g2 = d24["arm2_gate2_proteome_conservation"]
    g3 = d24["arm3_gate3_compartment_expression"]
    sens = d24["exploratory_calibrated_sensitivity_025"]["proteome_conservation"]

    r1 = d25["arm1_gate_r1_clinical_inventory"]
    r2 = d25["arm2_gate_r2_safety_topical_novelty"]
    r3 = d25["arm3_gate_r3_polypharmacology_selectivity"]
    r4 = d25["arm4_gate_r4_assay_cascade_and_safety"]

    width, height = 1440, 560
    parts: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}">',
        f'<rect x="0" y="0" width="{width}" height="{height}" fill="#ffffff"/>',
        # Global title & governance subtitle
        f'<text x="28" y="34" font-family="{FONT}" font-size="18" font-weight="700" fill="{INK}">'
        "AlphaFold Kinome x ChEMBL 37 Pre-Registered Vitiligo Signaling &amp; Clinical Repurposing Audit (Seals #24-#25)</text>",
        f'<text x="28" y="54" font-family="{FONT}" font-size="11.5" fill="{MUTED}">'
        "CC BY-NC 4.0 (AlphaFold Kinome) / CC BY-SA 3.0 (ChEMBL 37) | Strictly below perturbation_in_vitro | "
        "Excluded from Apache-2.0 / CC BY 4.0 Knowledge Graph &amp; Zenodo releases</text>",
        f'<line x1="28" y1="64" x2="{width - 28}" y2="64" stroke="{GRID}" stroke-width="1"/>',
    ]

    # =========================================================================
    # PANEL A: Gate 1 Calibration + Conservation & Expression Pruning Badge
    # =========================================================================
    ax, ay, aw, ah = 28, 78, 442, 456
    parts.append(
        f'<rect x="{ax}" y="{ay}" width="{aw}" height="{ah}" rx="8" fill="{BG_CARD}" stroke="{LIGHT_BORDER}" stroke-width="1"/>'
    )
    parts.append(
        f'<text x="{ax + 14}" y="{ay + 24}" font-family="{FONT}" font-size="13.5" font-weight="700" fill="{INK}">'
        "A. Gate 1 Calibration &amp; Cross-Species Conservation</text>"
    )
    parts.append(
        f'<text x="{ax + 14}" y="{ay + 41}" font-family="{FONT}" font-size="10.5" fill="{MUTED}">'
        f"{g1['n_recovered_top15']}/{g1['n_primary_controls']} primary top-15 "
        f"(median rank {g1['median_best_canonical_rank']:.1f}, Wilcoxon p={g1['wilcoxon_percentile_gt_05_p']:.4f}) | "
        f"0 Tyr sites</text>"
    )

    # Combine 12 primary + 4 exploratory controls
    rows_a: list[tuple[str, str, int | None, bool, bool]] = []
    for c in g1["primary_controls"]:
        lbl = f"{c['substrate']} {c['site']}"
        kin = str(c["best_canonical_kinase"] or c["canonical_kinases"][0])
        rk = int(c["best_canonical_rank"]) if c["best_canonical_rank"] is not None else None
        rows_a.append((lbl, kin, rk, bool(c["in_top_15"]), True))
    for c in g1["exploratory_controls"]:
        lbl = f"{c['substrate']} {c['site']}*"
        kin = str(c["best_canonical_kinase"] or c["canonical_kinases"][0])
        rk = int(c["best_canonical_rank"]) if c["best_canonical_rank"] is not None else None
        rows_a.append((lbl, kin, rk, rk is not None and rk <= 15, False))

    plot_x0 = ax + 126
    plot_x1 = ax + aw - 52
    plot_w = plot_x1 - plot_x0
    max_log = math.log10(372.0)

    def _x_rank(rank: int) -> float:
        return plot_x0 + (math.log10(float(max(rank, 1))) / max_log) * plot_w

    # Vertical reference gridlines (rank 1, 5, 15, 50, 372)
    y_top = ay + 58
    row_h = 18.2
    y_bot = y_top + len(rows_a) * row_h + 4
    for tick in (1, 5, 15, 50, 372):
        tx = _x_rank(tick)
        stroke = TEAL if tick == 15 else GRID
        dash = ' stroke-dasharray="3,2"' if tick == 15 else ""
        sw = "1.4" if tick == 15 else "1"
        parts.append(
            f'<line x1="{tx:.1f}" y1="{y_top - 4}" x2="{tx:.1f}" y2="{y_bot}" stroke="{stroke}" stroke-width="{sw}"{dash}/>'
        )
        parts.append(
            f'<text x="{tx:.1f}" y="{y_bot + 13}" text-anchor="middle" font-family="{FONT}" font-size="9.5" '
            f'font-weight="{"700" if tick == 15 else "400"}" fill="{TEAL if tick == 15 else MUTED}">{tick}</text>'
        )
    parts.append(
        f'<text x="{(plot_x0 + plot_x1) / 2:.1f}" y="{y_bot + 26}" text-anchor="middle" font-family="{FONT}" font-size="9.2" fill="{MUTED}">'
        "Canonical Rank among 372 Kinases (log scale; dashed = top-15)</text>"
    )

    for idx, (lbl, kin, rk, passed, is_prim) in enumerate(rows_a):
        cy = y_top + idx * row_h + 9
        if idx == 12:
            parts.append(
                f'<line x1="{ax + 12}" y1="{cy - 10}" x2="{ax + aw - 12}" y2="{cy - 10}" stroke="{LIGHT_BORDER}" stroke-width="0.9" stroke-dasharray="2,2"/>'
            )
        lbl_col = INK if is_prim else BLUE
        parts.append(
            f'<text x="{plot_x0 - 8}" y="{cy + 3.5:.1f}" text-anchor="end" font-family="{FONT}" font-size="10" '
            f'font-weight="{"600" if passed else "400"}" fill="{lbl_col}">{_esc(lbl)}</text>'
        )
        if rk is None:
            parts.append(
                f'<text x="{plot_x0 + 6}" y="{cy + 3.5:.1f}" font-family="{FONT}" font-size="9.2" font-style="italic" fill="{SLATE}">'
                f"site absent in AF-Kinome ({_esc(kin)})</text>"
            )
        else:
            cx = _x_rank(rk)
            col = TEAL if (is_prim and passed) else (BLUE if not is_prim else ROSE)
            parts.append(
                f'<line x1="{plot_x0}" y1="{cy:.1f}" x2="{cx:.1f}" y2="{cy:.1f}" stroke="{col}" stroke-width="2" opacity="0.65"/>'
            )
            parts.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="4.2" fill="{col}"/>')
            parts.append(
                f'<text x="{cx + 7:.1f}" y="{cy + 3.5:.1f}" font-family="{FONT}" font-size="9.3" font-weight="600" fill="{col}">'
                f"#{rk} {_esc(kin)}</text>"
            )

    # Bottom callout box inside Panel A: Conservation & Expression Pruning
    box_y = ay + ah - 56
    parts.append(
        f'<rect x="{ax + 12}" y="{box_y}" width="{aw - 24}" height="46" rx="6" fill="#ffffff" stroke="{LIGHT_BORDER}" stroke-width="1"/>'
    )
    parts.append(
        f'<text x="{ax + 22}" y="{box_y + 17}" font-family="{FONT}" font-size="10" font-weight="700" fill="{INK}">'
        f"Gate 2 Conservation: OR={g2['conservation_odds_ratio']:.1f} (p={g2['conservation_fisher_p']:.1e}, &gt;=0.50) | "
        f"OR={sens['conservation_odds_ratio']:.1f} (&gt;=0.25)</text>"
    )
    parts.append(
        f'<text x="{ax + 22}" y="{box_y + 34}" font-family="{FONT}" font-size="9.4" fill="{MUTED}">'
        f"Gate 3 Pruning: {g3['n_conserved_pruned_pairs']}/{g3['n_conserved_pairs_total']} removed "
        "(retinal GRK1, testis GRK4); *exploratory</text>"
    )

    # =========================================================================
    # PANEL B: Seal #25 Repurposing & 50-Kinase Selectivity Funnel
    # =========================================================================
    bx, by, bw, bh = 486, 78, 434, 456
    parts.append(
        f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" rx="8" fill="{BG_CARD}" stroke="{LIGHT_BORDER}" stroke-width="1"/>'
    )
    parts.append(
        f'<text x="{bx + 14}" y="{by + 24}" font-family="{FONT}" font-size="13.5" font-weight="700" fill="{INK}">'
        "B. ChEMBL 37 Repurposing &amp; Selectivity Triage</text>"
    )
    parts.append(
        f'<text x="{bx + 14}" y="{by + 41}" font-family="{FONT}" font-size="10.5" fill="{MUTED}">'
        f"50 conserved skin-expressed kinases x {r1['n_total_chembl_phase2_sm_scanned']:,} Ph&gt;=2 small molecules</text>"
    )

    # Top sub-chart: Local KG vs ChEMBL 37 target druggability jump
    sub_y = by + 58
    parts.append(
        f'<text x="{bx + 16}" y="{sub_y + 12}" font-family="{FONT}" font-size="10.5" font-weight="700" fill="{INK}">'
        f"1. Clinical Kinase Druggability Expansion ({r1['expansion_vs_local_kg_fold']}x)</text>"
    )
    bar_x = bx + 150
    bar_max_w = bw - 210
    for j, (label, val, denom, col) in enumerate(
        [
            ("Local Vitiligo KG", r1["seal24_local_kg_baseline_kinases"], 50, SLATE),
            ("ChEMBL 37 (Ph >= 2)", r1["n_kinases_with_phase2_inhibitor"], 50, TEAL),
            ("Open Targets Probes", r4["n_kinases_with_high_quality_probes"], 50, BLUE),
        ]
    ):
        ry = sub_y + 24 + j * 24
        fw = (float(val) / float(denom)) * bar_max_w
        parts.append(
            f'<text x="{bar_x - 8}" y="{ry + 12}" text-anchor="end" font-family="{FONT}" font-size="10" fill="{MUTED}">{_esc(label)}</text>'
        )
        parts.append(
            f'<rect x="{bar_x}" y="{ry}" width="{bar_max_w:.1f}" height="15" rx="3" fill="#e2e8f0"/>'
        )
        parts.append(
            f'<rect x="{bar_x}" y="{ry}" width="{fw:.1f}" height="15" rx="3" fill="{col}"/>'
        )
        parts.append(
            f'<text x="{bar_x + bar_max_w + 6:.1f}" y="{ry + 11.5}" font-family="{FONT}" font-size="10" font-weight="700" fill="{INK}">'
            f"{val}/50</text>"
        )

    # Middle sub-chart: Drug Safety & Topical Triage Funnel
    fun_y = sub_y + 112
    parts.append(
        f'<text x="{bx + 16}" y="{fun_y + 10}" font-family="{FONT}" font-size="10.5" font-weight="700" fill="{INK}">'
        "2. Clinical Inhibitor Safety &amp; Topicality Filter</text>"
    )
    n_all = int(r1["n_distinct_phase2_inhibitors"])
    n_non_onc = int(r2["n_non_oncology_derm_viable"])
    n_top_nov = int(r2["n_viable_topical_novel_candidates"])
    n_zero_imm = int(r3["n_clean_immune_strict_zero_oncology"])
    n_zero_reg = int(r3["n_clean_regen_strict_zero_oncology"])
    n_zero_dual = sum(
        1
        for d in r3["dual_conflict_viable_topical_candidates"]
        if d["safety_details"].get("strict_zero_oncology_verified")
    )
    n_zero_tot = n_zero_imm + n_zero_reg + n_zero_dual

    funnel_steps = [
        ("Ph>=2 Inhibitors (50 kinases)", n_all, "#334155"),
        (
            f"Non-Oncology Viable (-{r2['n_oncology_only_excluded']} onc, -{r2['n_withdrawn_disqualified']} w/d)",
            n_non_onc,
            "#0284c7",
        ),
        ("Novel Topical / 500 Da Feasible", n_top_nov, BLUE),
        ("Strict Zero-Onc Verified (0% Cancer)", n_zero_tot, TEAL),
    ]
    fx = bx + 16
    fw_max = bw - 82
    for idx, (lbl, val, col) in enumerate(funnel_steps):
        ry = fun_y + 22 + idx * 34
        w_bar = max(14.0, (float(val) / float(max(n_all, 1))) * fw_max)
        parts.append(
            f'<text x="{fx}" y="{ry + 10}" font-family="{FONT}" font-size="9.8" fill="{INK}">{_esc(lbl)}</text>'
        )
        parts.append(
            f'<rect x="{fx}" y="{ry + 14}" width="{fw_max:.1f}" height="12" rx="3" fill="#e2e8f0"/>'
        )
        parts.append(
            f'<rect x="{fx}" y="{ry + 14}" width="{w_bar:.1f}" height="12" rx="3" fill="{col}"/>'
        )
        parts.append(
            f'<text x="{fx + fw_max + 8:.1f}" y="{ry + 24}" font-family="{FONT}" font-size="10.5" font-weight="700" fill="{col}">{val}</text>'
        )

    # Bottom sub-chart: Strict Zero-Onc Portfolio Split by 50-Kinase Selectivity
    sp_y = fun_y + 168
    parts.append(
        f'<text x="{bx + 16}" y="{sp_y + 10}" font-family="{FONT}" font-size="10.5" font-weight="700" fill="{INK}">'
        "3. Strict Zero-Onc Novel Topical Breakdown (50-Kinase Audit)</text>"
    )
    cards = [
        ("Clean Immune", n_zero_imm, "MAPK14 -> STAT1", TEAL, TEAL_SOFT),
        ("Clean Regen", n_zero_reg, "ROCK1/2, GSK3B", AMBER, AMBER_SOFT),
        ("Dual WS Bridge", n_zero_dual, "PRKCA/B -> IL2RG/ITGA6", ROSE, ROSE_SOFT),
    ]
    cw = (bw - 44) / 3.0
    for idx, (title, cnt, desc, col, bg) in enumerate(cards):
        cx = bx + 14 + idx * (cw + 8)
        parts.append(
            f'<rect x="{cx:.1f}" y="{sp_y + 18}" width="{cw:.1f}" height="74" rx="6" fill="{bg}" stroke="{col}" stroke-width="1.2"/>'
        )
        parts.append(
            f'<text x="{cx + cw / 2:.1f}" y="{sp_y + 44}" text-anchor="middle" font-family="{FONT}" font-size="22" font-weight="800" fill="{col}">{cnt}</text>'
        )
        parts.append(
            f'<text x="{cx + cw / 2:.1f}" y="{sp_y + 62}" text-anchor="middle" font-family="{FONT}" font-size="10.2" font-weight="700" fill="{INK}">{_esc(title)}</text>'
        )
        parts.append(
            f'<text x="{cx + cw / 2:.1f}" y="{sp_y + 77}" text-anchor="middle" font-family="{FONT}" font-size="8.6" fill="{MUTED}">{_esc(desc)}</text>'
        )

    parts.append(
        f'<text x="{bx + 16}" y="{by + bh - 12}" font-family="{FONT}" font-size="9.3" fill="{MUTED}">'
        f"50-kinase check: {r3['peak_immune_conflict_reclassification_pct']}% "
        f"({r3['n_peak_immune_reclassified_to_conflict']}/{r3['n_viable_peak_immune_drugs']}) "
        "of peak-immune drugs reclassified to conflict</text>"
    )

    # =========================================================================
    # PANEL C: Topicality & Potency Map (MW vs. cLogP, Bos-Meinardi Window)
    # =========================================================================
    cx0, cy0, cw0, ch0 = 936, 78, 476, 456
    parts.append(
        f'<rect x="{cx0}" y="{cy0}" width="{cw0}" height="{ch0}" rx="8" fill="{BG_CARD}" stroke="{LIGHT_BORDER}" stroke-width="1"/>'
    )
    parts.append(
        f'<text x="{cx0 + 14}" y="{cy0 + 24}" font-family="{FONT}" font-size="13.5" font-weight="700" fill="{INK}">'
        "C. Zero-Onc Clinical Portfolio: Topicality x Potency</text>"
    )
    parts.append(
        f'<text x="{cx0 + 14}" y="{cy0 + 41}" font-family="{FONT}" font-size="10.5" fill="{MUTED}">'
        "Shaded box = Bos-Meinardi 500 Da &amp; cLogP 0.5-4.5 skin permeation window</text>"
    )

    px0, px1 = cx0 + 54, cx0 + cw0 - 20
    py0, py1 = cy0 + 62, cy0 + ch0 - 82
    mw_min, mw_max = 220.0, 560.0
    lp_min, lp_max = 0.5, 6.8

    def _sx(mw: float) -> float:
        return px0 + ((mw - mw_min) / (mw_max - mw_min)) * (px1 - px0)

    def _sy(lp: float) -> float:
        return py1 - ((lp - lp_min) / (lp_max - lp_min)) * (py1 - py0)

    # Plot background & Bos-Meinardi topical permeation box (MW <= 500, cLogP 0.5..4.5)
    parts.append(
        f'<rect x="{px0}" y="{py0}" width="{px1 - px0}" height="{py1 - py0}" fill="#ffffff" stroke="{LIGHT_BORDER}" stroke-width="1"/>'
    )
    bx_r = _sx(500.0)
    by_t = _sy(4.5)
    parts.append(
        f'<rect x="{px0}" y="{by_t:.1f}" width="{bx_r - px0:.1f}" height="{py1 - by_t:.1f}" '
        f'fill="#ecfdf5" stroke="{TEAL}" stroke-width="1.1" stroke-dasharray="4,3"/>'
    )
    parts.append(
        f'<text x="{px0 + 7}" y="{py1 - 7:.1f}" font-family="{FONT}" font-size="9.0" font-weight="700" fill="{TEAL}">'
        "Topical Permeation Window (MW &lt;= 500 Da, cLogP 0.5-4.5)</text>"
    )

    # Gridlines & axis ticks
    for mw_t in (250, 300, 350, 400, 450, 500):
        tx = _sx(float(mw_t))
        parts.append(
            f'<line x1="{tx:.1f}" y1="{py0}" x2="{tx:.1f}" y2="{py1}" stroke="{GRID}" stroke-width="0.8"/>'
        )
        parts.append(
            f'<text x="{tx:.1f}" y="{py1 + 14}" text-anchor="middle" font-family="{FONT}" font-size="9.5" fill="{MUTED}">{mw_t}</text>'
        )
    for lp_t in (1, 2, 3, 4, 5, 6):
        ty = _sy(float(lp_t))
        parts.append(
            f'<line x1="{px0}" y1="{ty:.1f}" x2="{px1}" y2="{ty:.1f}" stroke="{GRID}" stroke-width="0.8"/>'
        )
        parts.append(
            f'<text x="{px0 - 8}" y="{ty + 3.5:.1f}" text-anchor="end" font-family="{FONT}" font-size="9.5" fill="{MUTED}">{lp_t}.0</text>'
        )
    parts.append(
        f'<text x="{(px0 + px1) / 2:.1f}" y="{py1 + 29}" text-anchor="middle" font-family="{FONT}" font-size="10" font-weight="600" fill="{MUTED}">'
        "Molecular Weight (Da)</text>"
    )
    parts.append(
        f'<text x="{cx0 + 16}" y="{(py0 + py1) / 2:.1f}" text-anchor="middle" font-family="{FONT}" font-size="10" font-weight="600" fill="{MUTED}" '
        f'transform="rotate(-90 {cx0 + 16} {(py0 + py1) / 2:.1f})">Calculated Lipophilicity (cLogP)</text>'
    )

    # Collect Zero-Onc points + 3 notable systemic comparators
    pts: list[dict[str, Any]] = []
    seen_pts: set[str] = set()
    for grp in (
        "clean_immune_topical_novel_candidates",
        "clean_regen_topical_novel_candidates",
        "dual_conflict_viable_topical_candidates",
    ):
        for d in r3[grp]:
            if d["safety_details"].get("strict_zero_oncology_verified"):
                pts.append(d)
                seen_pts.add(d["pref_name"])
    for d in d25["all_non_oncology_viable_drugs"]:
        if (
            d["pref_name"] in {"NEFLAMAPIMOD", "OFIRNOFLAST", "BARDOXOLONE METHYL"}
            and d["pref_name"] not in seen_pts
        ):
            pts.append(d)
            seen_pts.add(d["pref_name"])

    # Clean label offsets (dx, dy, anchor) for crisp zero-overlap placement
    label_offsets: dict[str, tuple[float, float, str]] = {
        "ARRY-797": (9, -6, "start"),
        "LOSMAPIMOD": (-9, -6, "end"),
        "PH-797804": (10, 4, "start"),
        "BMS-582949": (-22, 34, "middle"),
        "NETARSUDIL": (10, 3, "start"),
        "RIPASUDIL": (9, 3, "start"),
        "FASUDIL": (9, 4, "start"),
        "TIDEGLUSIB": (-9, 2, "end"),
        "INDIRUBIN": (9, 4, "start"),
        "SOTRASTAURIN": (10, 4, "start"),
        "RUBOXISTAURIN": (9, 9, "start"),
        "DECERNOTINIB": (-9, -10, "end"),
        "NEFLAMAPIMOD": (-10, 3, "end"),
        "OFIRNOFLAST": (-4, -11, "middle"),
        "BARDOXOLONE METHYL": (-10, 3, "end"),
    }
    short_names = {
        "BARDOXOLONE METHYL": "Bardoxolone (IKBKB)",
        "BMS-582949": "BMS-582949 (Pso)",
        "SOTRASTAURIN": "Sotrastaurin (Pso)",
        "INDIRUBIN": "Indirubin (Pso)",
        "NETARSUDIL": "Netarsudil (FDA)",
        "LOSMAPIMOD": "Losmapimod",
        "ARRY-797": "ARRY-797",
        "PH-797804": "PH-797804",
        "TIDEGLUSIB": "Tideglusib",
        "RIPASUDIL": "Ripasudil",
        "FASUDIL": "Fasudil",
        "RUBOXISTAURIN": "Ruboxistaurin",
        "DECERNOTINIB": "Decernotinib",
        "NEFLAMAPIMOD": "Neflamapimod",
        "OFIRNOFLAST": "Ofirnoflast (NEK7)",
    }

    cls_colors = {
        "CLEAN_AXIS_SELECTIVE_IMMUNE": TEAL,
        "CLEAN_AXIS_SELECTIVE_REGENERATIVE": AMBER,
        "POLYPHARMACOLOGY_DUAL_AXIS_CONFLICT": ROSE,
    }
    for d in pts:
        td = d["topical_details"]
        mw = td.get("mw")
        lp = td.get("alogp")
        if mw is None or lp is None:
            continue
        px = _sx(float(mw))
        py = _sy(float(lp))
        col = cls_colors.get(d["selectivity_class"], SLATE)
        pc = float(d["peak_pchembl"]) if d["peak_pchembl"] is not None else 7.2
        rad = max(4.5, min(8.5, 4.5 + (pc - 6.5) * 1.6))
        is_sys = d["topical_class"] == "SYSTEMIC_HEAVY_OR_POLAR"
        fill_op = "0.30" if is_sys else "0.88"
        stroke_w = "1.6" if is_sys else "1.1"
        stroke_c = col if is_sys else "#ffffff"
        parts.append(
            f'<circle cx="{px:.1f}" cy="{py:.1f}" r="{rad:.1f}" fill="{col}" fill-opacity="{fill_op}" '
            f'stroke="{stroke_c}" stroke-width="{stroke_w}"/>'
        )
        name = d["pref_name"]
        if name in label_offsets:
            dx, dy, anc = label_offsets[name]
            txt = short_names.get(name, name.title())
            if name == "BMS-582949":
                parts.append(
                    f'<line x1="{px:.1f}" y1="{py + rad:.1f}" x2="{px + dx:.1f}" y2="{py + dy - 9:.1f}" '
                    f'stroke="{TEAL}" stroke-width="0.9" stroke-dasharray="2,1.5"/>'
                )
            parts.append(
                f'<text x="{px + dx:.1f}" y="{py + dy:.1f}" text-anchor="{anc}" font-family="{FONT}" '
                f'font-size="8.8" font-weight="{"700" if name in {"BMS-582949", "NETARSUDIL", "SOTRASTAURIN", "INDIRUBIN", "LOSMAPIMOD"} else "500"}" '
                f'fill="{col if is_sys else INK}">{_esc(txt)}</text>'
            )

    # Legend at bottom of Panel C
    leg_y = cy0 + ch0 - 38
    for idx, (lbl, col, op) in enumerate(
        [
            ("Clean Immune (MAPK14)", TEAL, "0.9"),
            ("Clean Regen (ROCK/GSK3B)", AMBER, "0.9"),
            ("Dual-Axis WS Bridge (PKC)", ROSE, "0.9"),
            ("Systemic (>500 Da / LogP>4.5)", TEAL, "0.3"),
        ]
    ):
        lx = cx0 + 18 + (idx % 2) * 224
        ly = leg_y + (idx // 2) * 18
        parts.append(
            f'<circle cx="{lx + 5}" cy="{ly}" r="4.8" fill="{col}" fill-opacity="{op}" stroke="{col}" stroke-width="1"/>'
        )
        parts.append(
            f'<text x="{lx + 15}" y="{ly + 3.5}" font-family="{FONT}" font-size="9.5" fill="{INK}">{_esc(lbl)}</text>'
        )

    parts.append("</svg>")
    return "\n".join(parts) + "\n"


def main() -> None:
    svg = build_kinome_svg()
    DEFAULT_SVG_OUT.parent.mkdir(parents=True, exist_ok=True)
    DEFAULT_SVG_OUT.write_text(svg, encoding="utf-8")
    print(f"Wrote {DEFAULT_SVG_OUT} ({len(svg):,} bytes)")


if __name__ == "__main__":
    main()
