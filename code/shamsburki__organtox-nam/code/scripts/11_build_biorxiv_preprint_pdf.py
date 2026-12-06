"""Step 11: Build a publication-grade combined bioRxiv Preprint PDF and copy-paste metadata pack.

Converts the audited, zero-slop OrganTox-NAM manuscript + Table 1 + high-resolution Figures 1-4
into a single clean, typeset PDF via semantic HTML/CSS + headless Google Chrome print-to-PDF,
with transparent AI-assistance disclosure, live GitHub URL, and bioRxiv portal metadata.
"""

from __future__ import annotations

import html
import re
import shutil
import subprocess
from pathlib import Path

OX_ROOT = Path(__file__).resolve().parents[1]
NBT_MD = OX_ROOT / "submissions" / "nature_biotechnology" / "Nature_Biotechnology_Manuscript.md"
NEJM_FIGS = OX_ROOT / "submissions" / "nejm_ai" / "figures"
BIO_DIR = OX_ROOT / "submissions" / "biorxiv"
BIO_DIR.mkdir(parents=True, exist_ok=True)

CHROME_BIN = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"

INLINE_RE = re.compile(r"(\*\*[^*]+\*\*|\*[^*]+\*|`[^`]+`|\^-?\d+(?:,\^-?\d+)*|https?://[^\s)]+)")


def md_inline_to_html(text: str) -> str:
    out: list[str] = []
    pos = 0
    for m in INLINE_RE.finditer(text):
        if m.start() > pos:
            out.append(html.escape(text[pos : m.start()]))
        tok = m.group(0)
        if tok.startswith("**") and tok.endswith("**"):
            out.append(f"<strong>{html.escape(tok[2:-2])}</strong>")
        elif tok.startswith("*") and tok.endswith("*"):
            out.append(f"<em>{html.escape(tok[1:-1])}</em>")
        elif tok.startswith("`") and tok.endswith("`"):
            inner = tok[1:-1]
            if "^" in inner:
                out.append(md_inline_to_html(inner))
            else:
                out.append(f"<code>{html.escape(inner)}</code>")
        elif tok.startswith("^"):
            sup_txt = tok.replace("^", "")
            out.append(f"<sup>{html.escape(sup_txt)}</sup>")
        elif tok.startswith("http"):
            clean_url = tok.rstrip(".")
            tail = tok[len(clean_url):]
            out.append(f'<a href="{html.escape(clean_url)}">{html.escape(clean_url)}</a>{html.escape(tail)}')
        pos = m.end()
    if pos < len(text):
        out.append(html.escape(text[pos:]))
    return "".join(out)


def render_table_html(lines: list[str]) -> str:
    rows = []
    for ln in lines:
        cells = [c.strip() for c in ln.strip().strip("|").split("|")]
        if all(re.match(r"^:?-{2,}:?$", c) for c in cells):
            continue
        rows.append(cells)
    if not rows:
        return ""
    buf = ['<div class="table-wrap"><table><thead><tr>']
    for c in rows[0]:
        buf.append(f"<th>{md_inline_to_html(c.replace('`', ''))}</th>")
    buf.append("</tr></thead><tbody>")
    for r_i, row in enumerate(rows[1:]):
        cls = ' class="summary-row"' if "Macro Mean" in row[0] else ""
        buf.append(f"<tr{cls}>")
        for c_i, val in enumerate(row):
            align = ' class="left"' if c_i == 0 else ""
            buf.append(f"<td{align}>{md_inline_to_html(val.replace('`', ''))}</td>")
        buf.append("</tr>")
    buf.append("</tbody></table></div>")
    return "".join(buf)


def build_biorxiv_html() -> str:
    # Use the full rich Nature Biotechnology Analysis manuscript (includes complete Results, Discussion, full Methods, 16 verified refs)
    raw = NBT_MD.read_text(encoding="utf-8")
    raw = raw.replace(
        "Source Data for Figs. 1-4 are provided in `Source_Data_Figures_1_to_4.xlsx`, and Supplementary Tables 1-6 are provided in `Supplementary_Tables_NBT.xlsx`.",
        "Supplementary Tables 1-6 are provided alongside this preprint in `bioRxiv_Supplementary_Tables.xlsx`, and Source Data for Figs. 1-4 are publicly archived in the GitHub repository (https://github.com/shamsburki/organtox-nam).",
    )
    raw = raw.replace(
        "Source Data are provided in `Source_Data_Figures_1_to_4.xlsx`.",
        "Source Data are archived in the public GitHub repository.",
    )

    # Parse sections cleanly
    title = raw.splitlines()[0].lstrip("# ").strip()
    abs_text = raw.split("## Abstract")[1].split("---")[0].strip()
    after_abs = raw.split("## Abstract")[1].split("---", 1)[1]
    intro_text = after_abs.split("## Results")[0].strip()
    results_and_disc = raw.split("## Results")[1].split("## Methods")[0].strip()
    methods_block = raw.split("## Methods")[1].split("## Figure Legends")[0].strip()
    fig_legends_block = raw.split("## Figure Legends")[1].split("## References")[0].strip()
    refs_block = raw.split("## References")[1].strip()

    # Extract individual figure legends
    legends: list[str] = []
    cur_leg: list[str] = []
    for ln in fig_legends_block.splitlines():
        if ln.strip().startswith("**Fig."):
            if cur_leg:
                legends.append(" ".join(cur_leg))
            cur_leg = [ln.strip()]
        elif ln.strip() and ln.strip() != "---":
            cur_leg.append(ln.strip())
    if cur_leg:
        legends.append(" ".join(cur_leg))

    # Convert markdown block to HTML paragraphs/headings/tables
    def block_to_html(block: str) -> str:
        lines = block.splitlines()
        out: list[str] = []
        i = 0
        while i < len(lines):
            ln = lines[i].rstrip()
            if not ln.strip() or ln.strip() == "---":
                i += 1
                continue
            if ln.strip().startswith("|"):
                tlines = []
                while i < len(lines) and lines[i].strip().startswith("|"):
                    tlines.append(lines[i])
                    i += 1
                out.append(render_table_html(tlines))
                continue
            if ln.startswith("## "):
                out.append(f"<h2>{md_inline_to_html(ln[3:].strip())}</h2>")
                i += 1
                continue
            if ln.startswith("### "):
                out.append(f"<h3>{md_inline_to_html(ln[4:].strip())}</h3>")
                i += 1
                continue
            if ln.strip().startswith("**Table 1."):
                out.append(f'<p class="table-caption">{md_inline_to_html(ln.strip())}</p>')
                i += 1
                continue
            out.append(f"<p>{md_inline_to_html(ln.strip())}</p>")
            i += 1
        return "\n".join(out)

    # Convert numbered references
    ref_items = []
    for ln in refs_block.splitlines():
        m = re.match(r"^(\d+)\.\s+(.*)$", ln.strip())
        if m:
            ref_items.append(f"<li>{md_inline_to_html(m.group(2))}</li>")
    refs_html = "<ol class=\"refs\">" + "\n".join(ref_items) + "</ol>"

    # Build individual inline figure HTML cards (Nature-style lowercase a/b/c matching Fig. 1-4 legends)
    nbt_figs = OX_ROOT / "submissions" / "nature_biotechnology" / "figures"
    fig_html_map: dict[int, str] = {}
    for idx in range(1, 5):
        img_uri = (nbt_figs / f"Fig{idx}.png").resolve().as_uri()
        leg_html = md_inline_to_html(legends[idx - 1]) if idx - 1 < len(legends) else f"<strong>Fig. {idx}.</strong>"
        fig_html_map[idx] = (
            f'<figure class="inline-figure">'
            f'<img src="{img_uri}" alt="Figure {idx}" />'
            f'<figcaption class="fig-caption">{leg_html}</figcaption>'
            f'</figure>'
        )

    # Inject Figures 1-4 inline inside Results in strict numerical order
    results_and_disc_html = block_to_html(results_and_disc)
    inline_anchors = [
        ("<h3>Five-organ clinical toxicity benchmark</h3>", 1),
        ("<h3>Mechanistic blindspots and drift</h3>", 2),
        ("<h3>Name blinding and tissue specificity</h3>", 3),
        ("<h2>Discussion</h2>", 4),
    ]
    for anchor, fig_idx in inline_anchors:
        assert anchor in results_and_disc_html, f"Missing anchor {anchor}"
        results_and_disc_html = results_and_disc_html.replace(
            anchor, f"{fig_html_map[fig_idx]}\n{anchor}", 1
        )

    # Transparent AI-assistance disclosure required by bioRxiv/openRxiv & medical journals
    ai_disclosure_html = (
        "<h3>Declaration of AI-assisted tools</h3>"
        "<p>Large language model coding and editorial assistants were used to help write Python data-processing "
        "scripts and check manuscript formatting and grammar. All study hypotheses, experimental designs, "
        "computational executions, primary data audits, statistical verifications, references, and clinical "
        "interpretations were independently verified by the author, who assumes full responsibility for the "
        "integrity and accuracy of the work.</p>"
    )

    # Format bioRxiv title-page + body cleanly
    doc_html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<title>{html.escape(title)}</title>
<style>
  @page {{
    size: A4 portrait;
    margin: 20mm 19mm 22mm 19mm;
    @bottom-center {{
      content: "Page " counter(page) " of " counter(pages);
      font-family: Arial, Helvetica, sans-serif;
      font-size: 8.5pt;
      color: #64748b;
    }}
  }}
  @page :first {{
    @top-left {{ content: none; }}
  }}
  body {{
    font-family: Georgia, "Times New Roman", serif;
    font-size: 10.2pt;
    line-height: 1.48;
    color: #0f172a;
    margin: 0;
  }}
  .preprint-banner {{
    font-family: Arial, Helvetica, sans-serif;
    font-size: 8.2pt;
    color: #475569;
    text-transform: uppercase;
    letter-spacing: 0.06em;
    border-bottom: 1.5pt solid #0f172a;
    padding-bottom: 4pt;
    margin-bottom: 12pt;
  }}
  h1 {{
    font-family: Arial, Helvetica, sans-serif;
    font-size: 16.5pt;
    line-height: 1.25;
    font-weight: 700;
    color: #0f172a;
    margin: 0 0 10pt 0;
  }}
  .author-block {{
    font-family: Arial, Helvetica, sans-serif;
    font-size: 9.8pt;
    line-height: 1.4;
    margin-bottom: 14pt;
    color: #1e293b;
  }}
  .author-name {{
    font-weight: 700;
    font-size: 10.8pt;
  }}
  .meta-line {{
    font-size: 8.8pt;
    color: #475569;
    margin-top: 3pt;
  }}
  .abstract-box {{
    background: #f8fafc;
    border-left: 3pt solid #0f766e;
    padding: 10pt 12pt;
    margin: 10pt 0 16pt 0;
  }}
  .abstract-box h2 {{
    margin-top: 0;
    font-size: 10.5pt;
    text-transform: uppercase;
    letter-spacing: 0.04em;
    color: #0f766e;
    border-bottom: none;
    padding-bottom: 0;
  }}
  .abstract-box p {{
    margin: 4pt 0 0 0;
    font-size: 9.8pt;
    line-height: 1.44;
  }}
  h2 {{
    font-family: Arial, Helvetica, sans-serif;
    font-size: 12.2pt;
    font-weight: 700;
    color: #0f172a;
    margin: 16pt 0 6pt 0;
    padding-bottom: 2pt;
    border-bottom: 0.75pt solid #cbd5e1;
    break-after: avoid;
    page-break-after: avoid;
  }}
  h3 {{
    font-family: Arial, Helvetica, sans-serif;
    font-size: 10.4pt;
    font-weight: 700;
    color: #1e293b;
    margin: 12pt 0 4pt 0;
    break-after: avoid;
    page-break-after: avoid;
  }}
  p {{
    margin: 0 0 7.5pt 0;
    text-align: justify;
    hyphens: auto;
  }}
  code {{
    font-family: inherit;
    font-size: inherit;
    background: none;
    padding: 0;
  }}
  sup {{
    font-size: 72%;
    line-height: 0;
  }}
  a {{
    color: #0369a1;
    text-decoration: none;
  }}
  .table-wrap {{
    margin: 10pt 0 5pt 0;
    break-inside: avoid;
    page-break-inside: avoid;
  }}
  table {{
    width: 100%;
    border-collapse: collapse;
    font-family: Arial, Helvetica, sans-serif;
    font-size: 6.9pt;
    line-height: 1.25;
  }}
  th {{
    background: #e2e8f0;
    color: #0f172a;
    font-weight: 700;
    text-align: center;
    padding: 4pt 3pt;
    border-top: 1.2pt solid #0f172a;
    border-bottom: 0.8pt solid #0f172a;
  }}
  th:first-child {{
    text-align: left;
  }}
  td {{
    text-align: center;
    padding: 3.5pt 3pt;
    border-bottom: 0.4pt solid #cbd5e1;
  }}
  td.left {{
    text-align: left;
    font-weight: 600;
  }}
  tr.summary-row td {{
    background: #f1f5f9;
    font-weight: 700;
    border-top: 0.8pt solid #475569;
    border-bottom: 1.2pt solid #0f172a;
  }}
  .table-caption {{
    font-family: Arial, Helvetica, sans-serif;
    font-size: 8.3pt;
    line-height: 1.35;
    color: #334155;
    margin: 4pt 0 12pt 0;
    text-align: left;
  }}
  .inline-figure {{
    break-inside: avoid;
    page-break-inside: avoid;
    margin: 12pt 0 14pt 0;
    padding: 8pt 9pt 7pt 9pt;
    border: 0.6pt solid #cbd5e1;
    border-radius: 2pt;
    background: #ffffff;
  }}
  .inline-figure img {{
    width: 100%;
    height: auto;
    display: block;
    margin: 0 auto 6pt auto;
  }}
  .fig-caption {{
    font-family: Arial, Helvetica, sans-serif;
    font-size: 8.2pt;
    line-height: 1.36;
    color: #1e293b;
    text-align: left;
    margin: 0;
  }}
  ol.refs {{
    font-family: Arial, Helvetica, sans-serif;
    font-size: 8.4pt;
    line-height: 1.38;
    padding-left: 16pt;
    margin: 6pt 0 0 0;
  }}
  ol.refs li {{
    margin-bottom: 3.5pt;
    text-align: left;
  }}
</style>
</head>
<body>
  <div class="preprint-banner">Preprint &nbsp;|&nbsp; bioRxiv Submission Draft &nbsp;|&nbsp; Bioinformatics &amp; Toxicology</div>
  <h1>{html.escape(title)}</h1>
  <div class="author-block">
    <div class="author-name">Shams Ur Rehman, MBBS<sup>1,*</sup></div>
    <div><sup>1</sup>Consultant Nephrologist, Southend University Hospital, Mid and South Essex NHS Trust, United Kingdom</div>
    <div class="meta-line"><sup>*</sup>Correspondence: Shams Ur Rehman, MBBS &nbsp;|&nbsp; Funding: None &nbsp;|&nbsp; Competing Interests: None declared &nbsp;|&nbsp; Code &amp; Data: <a href="https://github.com/shamsburki/organtox-nam">https://github.com/shamsburki/organtox-nam</a></div>
  </div>

  <div class="abstract-box">
    <h2>Abstract</h2>
    <p>{md_inline_to_html(abs_text)}</p>
  </div>

  <h2>Introduction</h2>
  {block_to_html(intro_text)}

  <h2>Results</h2>
  {results_and_disc_html}

  <h2>Methods</h2>
  {block_to_html(methods_block)}
  {ai_disclosure_html}

  <h2>References</h2>
  {refs_html}
</body>
</html>
"""
    return doc_html


def write_metadata_guide() -> None:
    raw = NBT_MD.read_text(encoding="utf-8")
    title = raw.splitlines()[0].lstrip("# ").strip()
    abs_text = raw.split("## Abstract")[1].split("---")[0].strip()

    guide = f"""=== BIORXIV SUBMISSION PORTAL COPY-PASTE METADATA ===
Portal URL: https://submit.biorxiv.org

1. MANUSCRIPT TYPE:
   New Results

2. PRIMARY SUBJECT AREA (choose one):
   Bioinformatics
   (Alternative strong fit: Pharmacology and Toxicology)

3. TITLE (71 characters):
   {title}

4. ABSTRACT (142 words, plain text ready to paste):
   {abs_text}

5. AUTHOR:
   First/Given Name: Shams Ur
   Last/Family Name: Rehman
   Suffix / Degree: MBBS
   Affiliation: Consultant Nephrologist, Southend University Hospital, Mid and South Essex NHS Trust, United Kingdom
   Corresponding Author: Yes
   (Tip: link your free ORCID iD if you have one, or create one in 1 minute at https://orcid.org)

6. LICENSE RECOMMENDATION:
   CC-BY 4.0 International (allows maximum citation & reuse with attribution; compatible with both NEJM AI and Nature Biotechnology)
   (Alternative: CC-BY-NC 4.0 if you prefer non-commercial restriction)

7. COMPETING INTEREST STATEMENT:
   The author declares no competing financial or non-financial interests.

8. FUNDING STATEMENT:
   This study received no external funding.

9. DATA AVAILABILITY STATEMENT:
   All datasets analyzed in this study are publicly accessible without restricted access (FDA NCTR DILIrank 2.0, FDA NCTR DICTrank, ChEMBL v34, OpenFDA, CZ CELLxGENE Census 2025-11-08, KPMP, Open Targets Platform v26.9, Tahoe-100M, and google/cellgemma-e4b). Complete harmonized drug tables, exact bfloat16 prediction archives, Source Data, Supplementary Tables, and reproducible scripts are publicly available under an MIT license at https://github.com/shamsburki/organtox-nam.

10. AI-ASSISTED TECHNOLOGIES DISCLOSURE (for bioRxiv screening checkbox/text box):
    Large language model coding and editorial assistants were used to help write Python data-processing scripts and check formatting/grammar. All hypotheses, computational runs, statistical audits, citations, and clinical conclusions were independently verified by the author.

11. FILES TO UPLOAD:
    - Main Manuscript PDF (single combined file): OrganTox_NAM_bioRxiv_Preprint.pdf
    - Optional Supplemental Material: bioRxiv_Supplementary_Tables.xlsx
"""
    (BIO_DIR / "bioRxiv_Metadata_CopyPaste.txt").write_text(guide, encoding="utf-8")


def main() -> None:
    html_str = build_biorxiv_html()
    html_path = BIO_DIR / "_biorxiv_build.html"
    pdf_path = BIO_DIR / "OrganTox_NAM_bioRxiv_Preprint.pdf"
    html_path.write_text(html_str, encoding="utf-8")

    cmd = [
        CHROME_BIN,
        "--headless=new",
        "--disable-gpu",
        "--no-sandbox",
        "--allow-file-access-from-files",
        "--no-pdf-header-footer",
        f"--print-to-pdf={pdf_path}",
        html_path.resolve().as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    html_path.unlink(missing_ok=True)  # keep folder clean

    shutil.copy2(
        OX_ROOT / "submissions" / "nature_biotechnology" / "Supplementary_Tables_NBT.xlsx",
        BIO_DIR / "bioRxiv_Supplementary_Tables.xlsx",
    )
    write_metadata_guide()

    sz_mb = pdf_path.stat().st_size / (1024 * 1024)
    print(f"Built bioRxiv Preprint PDF -> {pdf_path} ({sz_mb:.2f} MB)")


if __name__ == "__main__":
    main()
