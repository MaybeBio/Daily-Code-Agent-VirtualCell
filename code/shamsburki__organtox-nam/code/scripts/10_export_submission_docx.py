"""Step 10: Export publication-formatted DOCX submission files for NEJM AI and Nature Biotechnology.

Converts markdown manuscripts, cover letters, supplementary appendix, and reporting summary
into clean academic Word (.docx) documents with:
  - Proper typography (Times New Roman 11pt for NEJM AI; Arial 10.5pt for Nature Biotechnology)
  - Real Word superscripts for Vancouver / Nature citations (^1, ^2, ^10,^11) and exponents (10^-4)
  - Proper bold, italic, and monospace formatting (no raw markdown tokens left behind!)
  - Professionally styled tables with shaded headers, repeating header rows, and compact cell fonts
  - Clean page margins (1 inch) and 1.5x line spacing on manuscripts for peer-review readability
"""

from __future__ import annotations

import re
from pathlib import Path

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Inches, Pt, RGBColor

OX_ROOT = Path(__file__).resolve().parents[1]
NEJM_DIR = OX_ROOT / "submissions" / "nejm_ai"
NBT_DIR = OX_ROOT / "submissions" / "nature_biotechnology"

# Inline markdown tokenizer handling **bold**, *italic*, `code`, and ^superscript (including 10^-4)
INLINE_RE = re.compile(
    r"(\*\*[^*]+\*\*|\*[^*]+\*|`[^`]+`|\^-?\d+(?:,\^-?\d+)*)"
)


def add_formatted_runs(para, text: str, font_name: str, font_size: float) -> None:
    # Clean markdown escape artifacts and expand `x 10^-4` cleanly
    pos = 0
    for m in INLINE_RE.finditer(text):
        if m.start() > pos:
            r = para.add_run(text[pos : m.start()])
            r.font.name = font_name
            r.font.size = Pt(font_size)
        tok = m.group(0)
        if tok.startswith("**") and tok.endswith("**"):
            r = para.add_run(tok[2:-2])
            r.bold = True
            r.font.name = font_name
            r.font.size = Pt(font_size)
        elif tok.startswith("*") and tok.endswith("*"):
            r = para.add_run(tok[1:-1])
            r.italic = True
            r.font.name = font_name
            r.font.size = Pt(font_size)
        elif tok.startswith("`") and tok.endswith("`"):
            inner = tok[1:-1]
            # Handle scientific notation inside backticks like `1.1 x 10^-7` or plain code/stats
            if "^" in inner:
                add_formatted_runs(para, inner, font_name, font_size)
            else:
                r = para.add_run(inner)
                r.font.name = font_name
                r.font.size = Pt(font_size)
        elif tok.startswith("^"):
            sup_txt = tok.replace("^", "")
            r = para.add_run(sup_txt)
            r.font.superscript = True
            r.font.name = font_name
            r.font.size = Pt(font_size)
        pos = m.end()
    if pos < len(text):
        r = para.add_run(text[pos:])
        r.font.name = font_name
        r.font.size = Pt(font_size)


def set_cell_shading(cell, fill_hex: str) -> None:
    shading = parse_xml(f'<w:shd {nsdecls("w")} w:fill="{fill_hex}"/>')
    cell._tc.get_or_add_tcPr().append(shading)


def set_table_borders(table) -> None:
    tblPr = table._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '<w:top w:val="single" w:sz="8" w:space="0" w:color="0F172A"/>'
        '<w:bottom w:val="single" w:sz="8" w:space="0" w:color="0F172A"/>'
        '<w:insideH w:val="single" w:sz="4" w:space="0" w:color="CBD5E1"/>'
        '<w:left w:val="none"/><w:right w:val="none"/><w:insideV w:val="none"/>'
        "</w:tblBorders>"
    )
    tblPr.append(borders)


def add_markdown_table(doc: Document, table_lines: list[str], font_name: str) -> None:
    rows = []
    for ln in table_lines:
        cells = [c.strip() for c in ln.strip().strip("|").split("|")]
        if all(re.match(r"^:?-{2,}:?$", c) for c in cells):
            continue
        rows.append(cells)
    if not rows:
        return
    n_cols = len(rows[0])
    tbl = doc.add_table(rows=len(rows), cols=n_cols)
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    set_table_borders(tbl)

    for r_i, row in enumerate(rows):
        tr = tbl.rows[r_i]
        if r_i == 0:
            trPr = tr._tr.get_or_add_trPr()
            trPr.append(OxmlElement("w:tblHeader"))
        for c_i, val in enumerate(row[:n_cols]):
            cell = tr.cells[c_i]
            if r_i == 0:
                set_cell_shading(cell, "E2E8F0")
            elif r_i == len(rows) - 1 and "Macro Mean" in row[0]:
                set_cell_shading(cell, "F1F5F9")
            p = cell.paragraphs[0]
            p.paragraph_format.space_before = Pt(2)
            p.paragraph_format.space_after = Pt(2)
            p.paragraph_format.line_spacing = 1.05
            p.alignment = WD_ALIGN_PARAGRAPH.LEFT if c_i == 0 else WD_ALIGN_PARAGRAPH.CENTER
            clean_val = val.replace("`", "")
            add_formatted_runs(p, clean_val, font_name, 7.5 if r_i > 0 else 7.8)
            if r_i == 0 or (r_i == len(rows) - 1 and "Macro Mean" in row[0]):
                for run in p.runs:
                    run.bold = True


def md_to_docx(md_path: Path, docx_path: Path, font_name: str = "Times New Roman", body_size: float = 11.0, line_spacing: float = 1.5) -> None:
    doc = Document()
    for sec in doc.sections:
        sec.top_margin = Inches(0.9)
        sec.bottom_margin = Inches(0.9)
        sec.left_margin = Inches(0.9)
        sec.right_margin = Inches(0.9)

    normal = doc.styles["Normal"]
    normal.font.name = font_name
    normal.font.size = Pt(body_size)
    normal.font.color.rgb = RGBColor(0x0F, 0x17, 0x2A)

    lines = md_path.read_text(encoding="utf-8").splitlines()
    i = 0
    while i < len(lines):
        line = lines[i].rstrip()
        if not line.strip() or line.strip() == "---":
            i += 1
            continue

        # Markdown table block
        if line.strip().startswith("|"):
            tbl_lines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                tbl_lines.append(lines[i])
                i += 1
            add_markdown_table(doc, tbl_lines, font_name)
            sp = doc.add_paragraph()
            sp.paragraph_format.space_after = Pt(4)
            continue

        # Headings
        if line.startswith("# "):
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(4)
            p.paragraph_format.space_after = Pt(8)
            p.paragraph_format.line_spacing = 1.15
            add_formatted_runs(p, line[2:].strip(), font_name, body_size + 4.0)
            for run in p.runs:
                run.bold = True
            i += 1
            continue

        if line.startswith("## "):
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(12)
            p.paragraph_format.space_after = Pt(4)
            p.paragraph_format.keep_with_next = True
            add_formatted_runs(p, line[3:].strip(), font_name, body_size + 1.5)
            for run in p.runs:
                run.bold = True
            i += 1
            continue

        if line.startswith("### "):
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(8)
            p.paragraph_format.space_after = Pt(3)
            p.paragraph_format.keep_with_next = True
            add_formatted_runs(p, line[4:].strip(), font_name, body_size + 0.5)
            for run in p.runs:
                run.bold = True
            i += 1
            continue

        # Bullet / numbered list items
        m_num = re.match(r"^(\d+)\.\s+(.*)$", line.strip())
        m_bul = re.match(r"^-\s+(.*)$", line.strip())
        if m_bul:
            p = doc.add_paragraph(style="List Bullet")
            p.paragraph_format.space_after = Pt(3)
            p.paragraph_format.line_spacing = 1.25
            add_formatted_runs(p, m_bul.group(1), font_name, body_size - 0.5)
            i += 1
            continue
        if m_num:
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Inches(0.28)
            p.paragraph_format.first_line_indent = Inches(-0.28)
            p.paragraph_format.space_after = Pt(3)
            p.paragraph_format.line_spacing = 1.2
            add_formatted_runs(p, f"{m_num.group(1)}. {m_num.group(2)}", font_name, body_size - 0.5)
            i += 1
            continue

        # Standard prose paragraph
        p = doc.add_paragraph()
        p.paragraph_format.space_after = Pt(6)
        p.paragraph_format.line_spacing = line_spacing
        add_formatted_runs(p, line.strip(), font_name, body_size)
        i += 1

    doc.save(docx_path)
    print(f"Exported DOCX -> {docx_path}")


def main() -> None:
    # NEJM AI (Times New Roman 11pt, 1.5x spacing for manuscript)
    md_to_docx(NEJM_DIR / "NEJM_AI_Manuscript.md", NEJM_DIR / "NEJM_AI_Manuscript.docx", "Times New Roman", 11.0, 1.5)
    md_to_docx(NEJM_DIR / "NEJM_AI_Cover_Letter.md", NEJM_DIR / "NEJM_AI_Cover_Letter.docx", "Times New Roman", 11.0, 1.2)
    md_to_docx(NEJM_DIR / "NEJM_AI_Supplementary_Appendix.md", NEJM_DIR / "NEJM_AI_Supplementary_Appendix.docx", "Times New Roman", 10.5, 1.3)

    # Nature Biotechnology (Arial 10.5pt, 1.5x spacing for manuscript)
    md_to_docx(NBT_DIR / "Nature_Biotechnology_Manuscript.md", NBT_DIR / "Nature_Biotechnology_Manuscript.docx", "Arial", 10.5, 1.5)
    md_to_docx(NBT_DIR / "Nature_Biotechnology_Cover_Letter.md", NBT_DIR / "Nature_Biotechnology_Cover_Letter.docx", "Arial", 10.5, 1.2)
    md_to_docx(NBT_DIR / "Nature_Biotechnology_Reporting_Summary.md", NBT_DIR / "Nature_Biotechnology_Reporting_Summary.docx", "Arial", 10.0, 1.25)


if __name__ == "__main__":
    main()
