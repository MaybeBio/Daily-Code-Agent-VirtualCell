"""Render MANUSCRIPT.md to a clean typographic MANUSCRIPT.pdf via pandoc + weasyprint."""

from __future__ import annotations

import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CSS_PATH = ROOT / "scripts" / "manuscript.css"

CSS = """
@page {
    size: A4;
    margin: 15mm 14mm 16mm 14mm;
    @bottom-center {
        content: "scfm-io-loco-benchmark (v1.0.0)  |  Page " counter(page) " of " counter(pages);
        font-family: "Helvetica Neue", Arial, sans-serif;
        font-size: 8.2pt;
        color: #666666;
    }
}
header#title-block-header { display: none; }
body {
    font-family: "Helvetica Neue", Arial, sans-serif;
    font-size: 9.2pt;
    line-height: 1.42;
    color: #1A1A1A;
}
h1 {
    font-size: 14.8pt;
    line-height: 1.25;
    color: #0F172A;
    border-bottom: 1.5px solid #1D4ED8;
    padding-bottom: 6px;
    margin-top: 0;
    margin-bottom: 10px;
}
h2 {
    font-size: 11.6pt;
    color: #1D4ED8;
    margin-top: 14px;
    margin-bottom: 6px;
    page-break-after: avoid;
}
h3 {
    font-size: 10.1pt;
    color: #1E293B;
    margin-top: 10px;
    margin-bottom: 4px;
    page-break-after: avoid;
}
p { margin: 0 0 6.5px 0; text-align: justify; }
ul, ol { margin: 4px 0 8px 18px; padding: 0; }
li { margin-bottom: 3px; }
code {
    font-family: Menlo, Consolas, monospace;
    font-size: 7.7pt;
    background: #F1F5F9;
    color: #0F172A;
    padding: 0.5px 2.5px;
    border-radius: 2px;
}
table {
    width: 100%;
    border-collapse: collapse;
    margin: 8px 0 10px 0;
    font-size: 6.3pt;
    line-height: 1.25;
    table-layout: auto;
}
thead { display: table-header-group; }
tr { page-break-inside: avoid; }
th {
    background: #1D4ED8;
    color: #FFFFFF;
    font-weight: 600;
    text-align: left;
    padding: 3px 3.5px;
    border: 1px solid #CBD5E1;
}
th code {
    background: transparent;
    color: #FFFFFF;
    padding: 0;
    font-size: 6.3pt;
}
td {
    padding: 2.5px 3px;
    border: 1px solid #CBD5E1;
    vertical-align: top;
}
td code {
    font-size: 5.9pt;
    background: #F1F5F9;
    padding: 0.5px 1.5px;
    white-space: nowrap;
}
tr:nth-child(even) td { background: #F8FAFC; }
img {
    display: block;
    max-width: 100%;
    max-height: 138mm;
    width: auto;
    height: auto;
    margin: 8px auto 4px auto;
    page-break-inside: avoid;
}
figure {
    margin: 8px 0 10px 0;
    page-break-inside: avoid;
    text-align: center;
}
figcaption {
    font-size: 8.1pt;
    color: #475569;
    margin-top: 4px;
    font-style: italic;
}
a { color: #1D4ED8; text-decoration: none; }
"""


def main() -> None:
    CSS_PATH.write_text(CSS.strip() + "\n", encoding="utf-8")
    html_out = ROOT / "cache" / "manuscript.html"
    html_out.parent.mkdir(parents=True, exist_ok=True)
    pdf_out = ROOT / "MANUSCRIPT.pdf"
    subprocess.run(
        [
            "/opt/homebrew/bin/pandoc",
            str(ROOT / "MANUSCRIPT.md"),
            "-f", "gfm",
            "-t", "html5",
            "--standalone",
            f"--css={CSS_PATH}",
            "--metadata", "pagetitle=scfm-io-loco-benchmark: Single-Cell Foundation Models vs Single-Gene CXCL13",
            "-o", str(html_out),
        ],
        check=True,
        cwd=str(ROOT),
    )
    subprocess.run(
        ["/opt/homebrew/bin/weasyprint", "--base-url", str(ROOT), str(html_out), str(pdf_out)],
        check=True,
        cwd=str(ROOT),
    )
    print(f"Built {pdf_out} ({pdf_out.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
