#!/usr/bin/env python3
"""Export the standalone Recruiting Clinical Trial Finder data and global geography audit.

    python scripts/trials/export_trial_finder.py

Writes:
1. ``exports/hf_space/trial_finder.json`` and ``exports/hf_space/trial_finder.json.gz``
   (strictly official registry records — zero preclinical drug rankings)
2. ``docs/safety-access/data/trial-access-geography-audit.json``
   (committed deterministic global trial-access & pediatric/registry blind-spot audit)
3. ``docs/safety-access/figures/fig_trial_access_geography.svg``
   (4-panel publication-grade vector SVG summarizing the global access audit)
"""

from __future__ import annotations

import argparse
import gzip
import html
import json
from pathlib import Path
from typing import Any

from sqlmodel import Session, select

from vitiligo.storage import Trial, get_engine
from vitiligo.trials.matcher import build_trial_finder_payload

ROOT = Path(__file__).resolve().parent.parent.parent
DEFAULT_SPACE_OUT = ROOT / "exports" / "hf_space" / "trial_finder.json"
DEFAULT_AUDIT_OUT = ROOT / "docs" / "safety-access" / "data" / "trial-access-geography-audit.json"
DEFAULT_SVG_OUT = ROOT / "docs" / "safety-access" / "figures" / "fig_trial_access_geography.svg"
FONT = "-apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif"


def _esc(txt: Any) -> str:
    return html.escape(str(txt), quote=True)


def render_geography_svg(audit: dict[str, Any]) -> str:
    """Render a crisp 4-panel Apache-2.0 vector SVG of global vitiligo trial access."""
    w, h = 1120, 620
    sm = audit["summary"]
    snap = audit["corpus_retrieved_through"]

    s: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" '
        f'style="font-family:{FONT};background:#ffffff;">',
        f'  <rect x="0" y="0" width="{w}" height="{h}" fill="#ffffff" rx="8"/>',
        '  <text x="24" y="30" font-size="16" font-weight="700" fill="#0f172a">'
        "Global Vitiligo Recruiting Clinical Trial Access &amp; Registry Coverage Audit</text>",
        f'  <text x="24" y="49" font-size="11" fill="#475569">'
        f"{sm['total_open_enrollment']} deduplicated open-enrollment vitiligo trials "
        f"({sm['recruiting']} recruiting, {sm['not_yet_recruiting']} not yet recruiting) across "
        f"{sm['countries_with_open_trials']} countries &amp; {sm['distinct_open_cities']} cities · "
        f"Snapshot through {snap} · Apache-2.0</text>",
        f'  <line x1="24" y1="59" x2="{w - 24}" y2="59" stroke="#e2e8f0" stroke-width="1"/>',
    ]

    def panel(x: int, y: int, pw: int, ph: int, title: str, sub: str) -> None:
        s.append(
            f'  <rect x="{x}" y="{y}" width="{pw}" height="{ph}" rx="7" '
            f'fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>'
        )
        s.append(
            f'  <text x="{x + 14}" y="{y + 22}" font-size="12.5" font-weight="700" '
            f'fill="#0f172a">{_esc(title)}</text>'
        )
        s.append(
            f'  <text x="{x + 14}" y="{y + 38}" font-size="9.8" fill="#64748b">{_esc(sub)}</text>'
        )

    # Panel A (top-left): Regional open trials stacked by CTGov vs Non-CTGov (ICTRP/EU CTIS/ISRCTN)
    ax, ay, aw, ah = 24, 72, 534, 260
    panel(
        ax,
        ay,
        aw,
        ah,
        "A. Open Trials by World Region & ClinicalTrials.gov Blind Spot",
        f"{sm['pct_missed_by_ctgov_only']:.1f}% ({sm['non_ctgov_open']}/{sm['total_open_enrollment']}) "
        "of open vitiligo trials are invisible on ClinicalTrials.gov alone",
    )
    regions = audit["by_region"]
    max_reg = max((r["open_trials"] for r in regions), default=1)
    bar_l = ax + 162
    bar_max_w = 246.0
    for i, r in enumerate(regions):
        cy = ay + 56 + i * 22
        tot = r["open_trials"]
        ct = r["ctgov_trials"]
        non_ct = r["non_ctgov_trials"]
        w_ct = bar_max_w * (ct / max_reg)
        w_non = bar_max_w * (non_ct / max_reg)
        s.append(
            f'  <text x="{bar_l - 8}" y="{cy + 11}" text-anchor="end" font-size="9.2" '
            f'font-weight="600" fill="#0f172a">{_esc(r["region"])}</text>'
        )
        if w_ct > 0:
            s.append(
                f'  <rect x="{bar_l}" y="{cy}" width="{w_ct:.1f}" height="14" rx="2" fill="#2563eb"/>'
            )
        if w_non > 0:
            s.append(
                f'  <rect x="{bar_l + w_ct:.1f}" y="{cy}" width="{w_non:.1f}" height="14" rx="2" fill="#f97316"/>'
            )
        if tot == 0:
            lbl = "0 trials (access desert)"
            col_l = "#dc2626"
        else:
            lbl = f"{tot} ({r['pct_missed_by_ctgov_only']:.0f}% non-CTGov)"
            col_l = "#334155"
        s.append(
            f'  <text x="{bar_l + w_ct + w_non + 6:.1f}" y="{cy + 11}" font-size="8.7" '
            f'font-weight="{"700" if tot == 0 else "500"}" fill="{col_l}">{_esc(lbl)}</text>'
        )
    ly = ay + ah - 12
    s.append(f'  <rect x="{ax + 16}" y="{ly - 8}" width="10" height="10" rx="2" fill="#2563eb"/>')
    s.append(
        f'  <text x="{ax + 30}" y="{ly}" font-size="8.8" fill="#1e293b">ClinicalTrials.gov ({sm["ctgov_open"]})</text>'
    )
    s.append(f'  <rect x="{ax + 168}" y="{ly - 8}" width="10" height="10" rx="2" fill="#f97316"/>')
    s.append(
        f'  <text x="{ax + 182}" y="{ly}" font-size="8.8" fill="#1e293b">WHO ICTRP / EU CTIS / ISRCTN ({sm["non_ctgov_open"]})</text>'
    )

    # Panel B (top-right): Top 10 countries (recent 2024+ vs verify-stale pre-2024)
    bx, by, bw, bh = 574, 72, 522, 260
    panel(
        bx,
        by,
        bw,
        bh,
        "B. Top 10 Countries by Open Trials & Registry Freshness",
        f"{sm['verify_stale_pre_2024']}/{sm['total_open_enrollment']} ({sm['pct_verify_stale']:.1f}%) "
        "open records have no update since 2023 and require live verification",
    )
    top_c = audit["by_country"][:10]
    max_c = max((c["open_trials"] for c in top_c), default=1)
    c_bar_l = bx + 112
    c_bar_max = 285.0
    for i, c in enumerate(top_c):
        cy_c = by + 54 + i * 18.2
        rec_n = c["recent_open_trials"]
        stale_n = c["open_trials"] - rec_n
        w_rec = c_bar_max * (rec_n / max_c)
        w_st = c_bar_max * (stale_n / max_c)
        s.append(
            f'  <text x="{c_bar_l - 8}" y="{cy_c + 10:.1f}" text-anchor="end" font-size="9.2" '
            f'font-weight="600" fill="#0f172a">{_esc(c["country"])}</text>'
        )
        if w_rec > 0:
            s.append(
                f'  <rect x="{c_bar_l}" y="{cy_c:.1f}" width="{w_rec:.1f}" height="12.5" rx="2" fill="#059669"/>'
            )
        if w_st > 0:
            s.append(
                f'  <rect x="{c_bar_l + w_rec:.1f}" y="{cy_c:.1f}" width="{w_st:.1f}" height="12.5" rx="2" fill="#cbd5e1"/>'
            )
        s.append(
            f'  <text x="{c_bar_l + w_rec + w_st + 6:.1f}" y="{cy_c + 10:.1f}" font-size="8.6" fill="#334155">'
            f"{c['open_trials']} ({rec_n} recent · {c['pediatric_eligible']} ped)</text>"
        )
    ly_b = by + bh - 12
    s.append(f'  <rect x="{bx + 16}" y="{ly_b - 8}" width="10" height="10" rx="2" fill="#059669"/>')
    s.append(
        f'  <text x="{bx + 30}" y="{ly_b}" font-size="8.8" fill="#1e293b">Updated/active 2024+ ({sm["recent_2024_plus"]})</text>'
    )
    s.append(
        f'  <rect x="{bx + 188}" y="{ly_b - 8}" width="10" height="10" rx="2" fill="#cbd5e1"/>'
    )
    s.append(
        f'  <text x="{bx + 202}" y="{ly_b}" font-size="8.8" fill="#1e293b">No update since &lt;=2023 — verify live ({sm["verify_stale_pre_2024"]})</text>'
    )

    # Panel C (bottom-left): Eligibility Coverage (Age / Pediatric, Subtype, Disease Activity)
    cx, cy0, cw, ch = 24, 348, 534, 248
    panel(
        cx,
        cy0,
        cw,
        ch,
        "C. Eligibility Coverage Across Open-Enrollment Trials",
        "Structured age bounds (7 pediatric-only trials) and section-aware subtype/activity parsing",
    )
    sub = audit["by_subtype"]
    act = audit["by_activity"]
    bars_c = [
        (
            "Age Eligibility",
            [
                ("Pediatric eligible (<18)", sm["pediatric_eligible_open"], "#059669"),
                ("Adult only (>=18)", sm["adult_only_open"], "#2563eb"),
                ("Age unspecified", sm["age_unspecified_open"], "#94a3b8"),
            ],
        ),
        (
            "Vitiligo Subtype",
            [
                ("Non-segmental", sub.get("non_segmental", 0), "#2563eb"),
                ("Both NSV & Seg", sub.get("both", 0), "#059669"),
                ("Segmental only", sub.get("segmental", 0), "#dc2626"),
                ("Unspecified", sub.get("unspecified", 0), "#94a3b8"),
            ],
        ),
        (
            "Disease Activity",
            [
                ("Stable", act.get("stable", 0), "#0284c7"),
                ("Active / Prog.", act.get("active_progressive", 0), "#f59e0b"),
                ("Both", act.get("both", 0), "#059669"),
                ("Unspecified", act.get("unspecified", 0), "#94a3b8"),
            ],
        ),
    ]
    total_n = max(sm["total_open_enrollment"], 1)
    bar_w_c = cw - 36
    for idx, (row_lbl, segs) in enumerate(bars_c):
        ry = cy0 + 62 + idx * 60
        s.append(
            f'  <text x="{cx + 18}" y="{ry - 6}" font-size="9.6" font-weight="700" fill="#0f172a">{_esc(row_lbl)}</text>'
        )
        cur_x = float(cx + 18)
        legend_bits: list[str] = []
        for lbl, cnt, col in segs:
            sw = bar_w_c * (cnt / total_n)
            if sw > 0.5:
                s.append(
                    f'  <rect x="{cur_x:.1f}" y="{ry}" width="{sw:.1f}" height="22" '
                    f'fill="{col}" stroke="#ffffff" stroke-width="1"/>'
                )
                if sw >= 24:
                    s.append(
                        f'  <text x="{cur_x + sw / 2:.1f}" y="{ry + 14.5}" text-anchor="middle" '
                        f'font-size="8.8" font-weight="700" fill="#ffffff">{cnt}</text>'
                    )
                cur_x += sw
            legend_bits.append(f"{lbl}: {cnt}")
        s.append(
            f'  <text x="{cx + 18}" y="{ry + 35}" font-size="8.3" fill="#475569">'
            f"{_esc(' · '.join(legend_bits))}</text>"
        )

    # Panel D (bottom-right): Top Interventional Treatment Modalities in Open Trials
    dx, dy0, dw, dh = 574, 348, 522, 248
    panel(
        dx,
        dy0,
        dw,
        dh,
        "D. Open Interventional Modalities (n = "
        f"{sm['interventional_open']} Interventional, {sm['observational_open']} Observational)",
        "Deterministic groups from official trial interventions & titles (multi-arm trials can span >1 group)",
    )
    groups = audit["by_interventional_group"][:9]
    max_g = max((g["open_trials"] for g in groups), default=1)
    g_l = dx + 178
    g_max_w = 278.0
    for i, g in enumerate(groups):
        gy = dy0 + 54 + i * 19.5
        gw = g_max_w * (g["open_trials"] / max_g)
        s.append(
            f'  <text x="{g_l - 8}" y="{gy + 10.5:.1f}" text-anchor="end" font-size="9.1" '
            f'font-weight="600" fill="#0f172a">{_esc(g["group"])}</text>'
        )
        s.append(
            f'  <rect x="{g_l}" y="{gy:.1f}" width="{gw:.1f}" height="13" rx="2.5" fill="#4f46e5" opacity="0.88"/>'
        )
        s.append(
            f'  <text x="{g_l + gw + 6:.1f}" y="{gy + 10.5:.1f}" font-size="8.8" font-weight="600" '
            f'fill="#334155">{g["open_trials"]}</text>'
        )
    s.append(
        f'  <text x="{dx + 16}" y="{dy0 + dh - 10}" font-size="8.4" fill="#64748b">'
        f"Excluded from open pool: {sm['active_closed_enrollment_excluded'].get('Active, not recruiting', 0)} "
        f"Active-not-recruiting, {sm['active_closed_enrollment_excluded'].get('Enrolling by invitation', 0)} "
        f"By-invitation, {sm['eu_rollover_excluded']} EU rollover; {sm['cross_registry_twins_merged']} twins merged.</text>"
    )

    s.append("</svg>")
    return "\n".join(s) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--space-out", type=Path, default=DEFAULT_SPACE_OUT)
    parser.add_argument("--audit-out", type=Path, default=DEFAULT_AUDIT_OUT)
    parser.add_argument("--svg-out", type=Path, default=DEFAULT_SVG_OUT)
    args = parser.parse_args()

    with Session(get_engine(), expire_on_commit=False) as session:
        trials = list(session.exec(select(Trial)))

    payload = build_trial_finder_payload(trials)

    # 1. Space JSON + deterministic gzip
    space_bytes = (
        json.dumps(payload, ensure_ascii=False, allow_nan=False, separators=(",", ":")) + "\n"
    ).encode("utf-8")
    args.space_out.parent.mkdir(parents=True, exist_ok=True)
    args.space_out.write_bytes(space_bytes)
    gz_path = args.space_out.with_name(args.space_out.name + ".gz")
    gz_path.write_bytes(gzip.compress(space_bytes, compresslevel=9, mtime=0))

    # 2. Committed global geography audit JSON
    args.audit_out.parent.mkdir(parents=True, exist_ok=True)
    args.audit_out.write_text(
        json.dumps(payload["geography_audit"], ensure_ascii=False, allow_nan=False, indent=2)
        + "\n",
        encoding="utf-8",
    )

    # 3. Vector SVG figure
    svg_text = render_geography_svg(payload["geography_audit"])
    args.svg_out.parent.mkdir(parents=True, exist_ok=True)
    args.svg_out.write_text(svg_text, encoding="utf-8")

    sm = payload["summary"]
    print(
        f"Exported {sm['total_open_enrollment']} open trials "
        f"({sm['recruiting']} recruiting, {sm['not_yet_recruiting']} not yet recruiting; "
        f"{sm['recent_2024_plus']} recent, {sm['verify_stale_pre_2024']} verify_stale; "
        f"{sm['non_ctgov_open']} non-CTGov = {sm['pct_missed_by_ctgov_only']}%)"
    )
    print(
        f"Wrote {args.space_out} ({len(space_bytes):,} bytes) & {gz_path} ({gz_path.stat().st_size:,} bytes)"
    )
    print(f"Wrote {args.audit_out} ({args.audit_out.stat().st_size:,} bytes)")
    print(f"Wrote {args.svg_out} ({args.svg_out.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
