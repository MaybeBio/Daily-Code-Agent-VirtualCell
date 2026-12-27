"""Unit and manuscript-integrity tests for ``scripts/review/render_preprints.py``."""

from __future__ import annotations

import importlib.util
import re
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
SCRIPT_PATH = ROOT / "scripts" / "review" / "render_preprints.py"

_spec = importlib.util.spec_from_file_location("render_preprints", SCRIPT_PATH)
assert _spec is not None and _spec.loader is not None
rp = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(rp)


def test_render_latex_html_core_constructs() -> None:
    """Offline LaTeX renderer handles fractions, roots, scripts, operators, and glyphs."""
    frac = rp.render_latex_html(r"\frac{R_{\text{obs}}}{N_{\text{rand}}}")
    assert 'class="m-frac"' in frac
    assert '<span class="m-rm">obs</span>' in frac
    assert '<span class="m-rm">rand</span>' in frac
    assert "\\" not in frac

    root = rp.render_latex_html(r"\sqrt{a^2 + b^2}")
    assert "\u221a" in root
    assert "<sup>" in root

    bb_complex = rp.render_latex_html(r"\mathbb{C}^{64}")
    assert "\u2102" in bb_complex
    assert "<sup>" in bb_complex

    # Non-BMP blackboard indicator uses bold upright fallback so no OS font renders tofu boxes
    bb_ind = rp.render_latex_html(r"\lambda \cdot \mathbb{I}[\text{loading}_a]")
    assert "\u03bb" in bb_ind
    assert '<strong class="m-bf">I</strong>' in bb_ind
    assert "\U0001d540" not in bb_ind

    cal = rp.render_latex_html(r"\mathcal{N}(-1.5, 1.0)")
    assert "\U0001d4a9" in cal
    assert "\u22121.5" in cal

    bar_hat = rp.render_latex_html(r"\bar{E}_{\text{TRM}} + \hat{y}_i")
    assert 'class="m-bar"' in bar_hat
    assert 'class="m-hat"' in bar_hat

    binom = rp.render_latex_html(r"1/\binom{n_1+n_2}{n_1}")
    assert "binom" not in binom
    assert '<span class="m-rm">C</span>(' in binom
    assert "<sub>" in binom


def test_preprocess_preserves_currency_dollars(tmp_path: Path) -> None:
    """Currency dollar figures on the same line are not misparsed as inline math."""
    sample = tmp_path / "sample.md"
    sample.write_text(
        "# Pricing\n\n"
        "Tacrolimus ($45/year) vs ruxolitinib ($14,658/year) and $166\u2013$340 against "
        "$47,747\u2013$100,271, with $p = 1.03 \\times 10^{-3}$.\n",
        encoding="utf-8",
    )
    rendered = rp.render_markdown_to_html(sample)
    assert "($45/year)" in rendered
    assert "($14,658/year)" in rendered
    assert "$166\u2013$340" in rendered
    assert "$47,747\u2013$100,271" in rendered
    assert "ZZTOKEN" not in rendered
    assert "\u00d7" in rendered
    assert "<sup>" in rendered


def test_real_methods_and_forecasting_preprints_render_cleanly() -> None:
    """All three manuscripts inline every SVG with zero leaked tokens, relative links, or raw LaTeX."""
    expected_svgs = {
        "vitiligo-methods-preprint-v2.0": 17,
        "vitiligo-cellgemma-preprint-v1.0": 4,
        "vitiligo-forecasting-preprint-v0.3": 3,
        "vitiligo-kinome-technical-note-v1.1": 3,
    }
    for slug, md_path in rp.DEFAULT_PREPRINTS:
        html_out = rp.render_markdown_to_html(md_path)
        assert html_out.startswith("<!doctype html>")
        assert html_out.count('<figure class="preprint-figure">') == expected_svgs[slug]
        assert "<img " not in html_out
        assert "ZZTOKEN" not in html_out
        assert "\U0001d540" not in html_out
        assert "/Users/" not in html_out

        # Every hyperlink in rendered preprints must be absolute or an in-page fragment (zero relative links)
        for href in re.findall(r'href="([^"]+)"', html_out):
            assert href.startswith(("http://", "https://", "mailto:", "#")), (
                f"Relative link leaked into {slug}: {href}"
            )

        # Strip <svg>, <pre>, and <style> before auditing visible prose + inline code for raw LaTeX
        body = re.search(r"<body>(.*)</body>", html_out, re.S)
        assert body is not None
        stripped = re.sub(r"<svg\b.*?</svg>", " ", body.group(1), flags=re.S)
        stripped = re.sub(r"<pre\b.*?</pre>", " ", stripped, flags=re.S)
        text_only = re.sub(r"<[^>]+>", " ", stripped)
        raw_latex = re.findall(r"\\[A-Za-z]+", text_only)
        assert raw_latex == [], f"Unexpected raw LaTeX in {slug}: {raw_latex}"

    # Verify Methods v2.0 bioRxiv readiness: currency figures, v1.6.1 Zenodo DOI, VAL-NICHE Fig 17, References
    methods_html = rp.render_markdown_to_html(rp.DEFAULT_PREPRINTS[0][1])
    assert "$45/year" in methods_html
    assert "$14,658/year" in methods_html
    assert "27/27" in methods_html
    assert "32/32" in methods_html
    assert "848.3 MB" in methods_html
    assert "COMPUTATIONAL_RESCUE_INSUFFICIENT_SEPARATION_REQUIRED" in methods_html
    assert "receptor blindness" in methods_html
    assert "MAVORIXAFOR" in methods_html
    assert "LINIFANIB" in methods_html
    assert "VAL-NICHE-2026-V1" in methods_html
    assert "10.5281/zenodo.25452855" in methods_html
    assert "25288393" not in methods_html
    assert "<h2>7. References</h2>" in methods_html

    cellgemma_html = rp.render_markdown_to_html(rp.DEFAULT_PREPRINTS[1][1])
    assert "Hedges" in cellgemma_html
    assert '<span class="m-rm">binom</span>' not in cellgemma_html
    assert "1/3,003" in cellgemma_html or "3,003" in cellgemma_html
    assert "NKG7" in cellgemma_html
    assert "sciplex" in cellgemma_html
    assert "10.5281/zenodo.25637393" in cellgemma_html
    assert "<h2>7. References</h2>" in cellgemma_html

    forecasting_html = rp.render_markdown_to_html(rp.DEFAULT_PREPRINTS[2][1])
    assert "27/27" in forecasting_html
    assert "32/32" in forecasting_html
    assert "2026-12-20" in forecasting_html
    assert "10.5281/zenodo.25452855" in forecasting_html
    assert "25288393" not in forecasting_html
    assert "<h2>8. References</h2>" in forecasting_html

    kinome_html = rp.render_markdown_to_html(rp.DEFAULT_PREPRINTS[3][1])
    assert "CC BY-NC 4.0" in kinome_html
    assert "11,466" in kinome_html
    assert "NCT01801358" in kinome_html
    assert "CTNNB1 179S" in kinome_html
    assert "ecd9cb0fa3b8" in kinome_html


def test_all_committed_figure_svgs_are_valid_xml() -> None:
    """Every committed preprint and Kinome SVG parses strictly as well-formed XML."""
    svgs = sorted(
        list((ROOT / "docs" / "figures").rglob("*.svg"))
        + list((ROOT / "docs" / "kinome" / "figures").rglob("*.svg"))
    )
    assert len(svgs) == 31
    for svg in svgs:
        root = ET.parse(svg).getroot()
        assert root.tag.endswith("svg"), f"Unexpected root tag in {svg}: {root.tag}"
