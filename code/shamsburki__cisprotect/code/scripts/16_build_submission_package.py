"""Build complete Elsevier Editorial Manager (.docx + 300-DPI figures + checklist + cover letter)
and bioRxiv preprint (.pdf) submission package for CisProtect.

Outputs in `manuscript/submission_package/`:
  1. CisProtect_KIR_Manuscript.docx            (Editorial Manager: continuous line numbers, 1.5x spaced, Tables 1-3, Figure Legends)
  2. CisProtect_KIR_Manuscript_Preview.pdf     (LibreOffice PDF rendering of the .docx for visual verification)
  3. CisProtect_bioRxiv_Preprint.pdf           (Publication-grade preprint PDF with inline Figures 1-4 & Tables 1-3 via Chrome headless)
  4. CisProtect_KIR_Cover_Letter.docx & .pdf   (Formal Editor-in-Chief cover letter)
  5. CisProtect_STROBE_TRIPOD_AI_Checklist.docx & .pdf (Combined STROBE + TRIPOD+AI checklist in landscape)
  6. Figure_1.png .. Figure_4.png + Graphical_Abstract.png (300-DPI standalone Elsevier figure files)
"""

from __future__ import annotations

import base64
import html as html_lib
import re
import shutil
import subprocess
from pathlib import Path

from docx import Document
from docx.enum.section import WD_ORIENT
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Inches, Pt, RGBColor

ROOT = Path(__file__).resolve().parents[1]
MS_DIR = ROOT / "manuscript"
RES_DIR = ROOT / "results"
SUB_DIR = MS_DIR / "submission_package"
SUB_DIR.mkdir(parents=True, exist_ok=True)
CHROME_BIN = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
SOFFICE_BIN = "/opt/homebrew/bin/soffice"

NAVY_HEX = "0F172A"
TEAL_HEX = "0F766E"
LIGHT_BG_HEX = "F1F5F9"
ALT_ROW_HEX = "F8FAFC"
BORDER_HEX = "CBD5E1"
GREEN_BG_HEX = "ECFDF5"
SLATE_HEX = "475569"

NAVY_RGB = RGBColor(0x0F, 0x17, 0x2A)
TEAL_RGB = RGBColor(0x0F, 0x76, 0x6E)
SLATE_RGB = RGBColor(0x47, 0x55, 0x69)
BODY_RGB = RGBColor(0x11, 0x18, 0x27)
WHITE_RGB = RGBColor(0xFF, 0xFF, 0xFF)

# Human gene symbols that should be italicized per HGNC convention when backticked in medical prose
GENE_SYMBOLS = {
    "HAVCR1", "SPP1", "CDH6", "CLU", "MMP7", "WFDC2", "VCAM1", "LCN2", "CDKN1A", "MDM2",
    "BTG2", "GADD45A", "GDF15", "BAX", "BBC3", "RPL15", "RPL10A", "RACK1", "RPS24", "EEF2",
    "NPM1", "DHRS2", "HMGCS1", "HSPA5", "DNAJB1", "INSIG1", "THBS1", "SPARC", "ALDOB",
    "GATM", "PCK1", "CXCL8", "CCL2", "CXCL5", "PTGS2", "ICAM1", "AQP1", "CUBN", "FXYD2",
    "GPX3", "DCDC2", "TPM1", "ARHGAP29", "SDC1", "PAX8", "IFITM3", "ADAMTS1", "MUC1",
    "PON2", "GTF2H5", "LGALS1", "SEC61G", "HINT1", "ALB", "FKBP1A", "CTSD", "PPIA",
    "DCXR", "GCDH", "IFNG", "TNF", "TGFB1",
}


# ---------------------------------------------------------------------------
# OOXML Helpers for python-docx
# ---------------------------------------------------------------------------
def enable_continuous_line_numbers(section) -> None:
    sectPr = section._sectPr
    ln = OxmlElement("w:lnNumType")
    ln.set(qn("w:countBy"), "1")
    ln.set(qn("w:restart"), "continuous")
    sectPr.append(ln)


def add_page_number_footer(section, left_text: str = "") -> None:
    footer = section.footer
    p = footer.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(0)
    p.paragraph_format.space_after = Pt(0)
    if left_text:
        r0 = p.add_run(left_text + "   |   Page ")
        r0.font.name = "Times New Roman"
        r0.font.size = Pt(9)
        r0.font.color.rgb = SLATE_RGB
    else:
        r0 = p.add_run("Page ")
        r0.font.name = "Times New Roman"
        r0.font.size = Pt(9)
        r0.font.color.rgb = SLATE_RGB

    for field in ("PAGE", "NUMPAGES"):
        if field == "NUMPAGES":
            rm = p.add_run(" of ")
            rm.font.name = "Times New Roman"
            rm.font.size = Pt(9)
            rm.font.color.rgb = SLATE_RGB
        r = p.add_run()
        r.font.name = "Times New Roman"
        r.font.size = Pt(9)
        r.font.color.rgb = SLATE_RGB
        fld_begin = OxmlElement("w:fldChar")
        fld_begin.set(qn("w:fldCharType"), "begin")
        instr = OxmlElement("w:instrText")
        instr.set(qn("xml:space"), "preserve")
        instr.text = f" {field} "
        fld_sep = OxmlElement("w:fldChar")
        fld_sep.set(qn("w:fldCharType"), "separate")
        fld_end = OxmlElement("w:fldChar")
        fld_end.set(qn("w:fldCharType"), "end")
        r._r.append(fld_begin)
        r._r.append(instr)
        r._r.append(fld_sep)
        r._r.append(fld_end)


def add_running_header(section, text: str) -> None:
    header = section.header
    p = header.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    r = p.add_run(text)
    r.font.name = "Times New Roman"
    r.font.size = Pt(9)
    r.font.italic = True
    r.font.color.rgb = SLATE_RGB


def set_cell_shading(cell, fill_hex: str) -> None:
    shd = parse_xml(f'<w:shd {nsdecls("w")} w:fill="{fill_hex}"/>')
    cell._tc.get_or_add_tcPr().append(shd)


def set_cell_margins(cell, top=60, bottom=60, left=90, right=90) -> None:
    tcPr = cell._tc.get_or_add_tcPr()
    tcMar = OxmlElement("w:tcMar")
    for m, val in (("top", top), ("bottom", bottom), ("left", left), ("right", right)):
        node = OxmlElement(f"w:{m}")
        node.set(qn("w:w"), str(val))
        node.set(qn("w:type"), "dxa")
        tcMar.append(node)
    tcPr.append(tcMar)


def set_table_borders(table, color_hex: str = BORDER_HEX) -> None:
    tblPr = table._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        f'<w:top w:val="single" w:sz="8" w:space="0" w:color="{NAVY_HEX}"/>'
        f'<w:bottom w:val="single" w:sz="8" w:space="0" w:color="{NAVY_HEX}"/>'
        f'<w:insideH w:val="single" w:sz="4" w:space="0" w:color="{color_hex}"/>'
        f'<w:left w:val="none"/><w:right w:val="none"/><w:insideV w:val="none"/>'
        f"</w:tblBorders>"
    )
    tblPr.append(borders)


def set_row_cant_split(row) -> None:
    trPr = row._tr.get_or_add_trPr()
    trPr.append(OxmlElement("w:cantSplit"))


def set_row_header(row) -> None:
    trPr = row._tr.get_or_add_trPr()
    trPr.append(OxmlElement("w:tblHeader"))


def add_bottom_border_to_paragraph(paragraph, color_hex: str = TEAL_HEX, sz: int = 12) -> None:
    pPr = paragraph._p.get_or_add_pPr()
    pBdr = parse_xml(
        f'<w:pBdr {nsdecls("w")}><w:bottom w:val="single" w:sz="{sz}" w:space="4" w:color="{color_hex}"/></w:pBdr>'
    )
    pPr.append(pBdr)


def add_shaded_box_paragraph(doc, title: str, body: str, fill_hex: str = "F0FDFA", border_hex: str = TEAL_HEX) -> None:
    tbl = doc.add_table(rows=1, cols=1)
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    tbl.autofit = False
    set_row_cant_split(tbl.rows[0])
    cell = tbl.cell(0, 0)
    cell.width = Inches(6.5)
    set_cell_shading(cell, fill_hex)
    set_cell_margins(cell, top=120, bottom=120, left=160, right=160)
    tcPr = cell._tc.get_or_add_tcPr()
    tcBorders = parse_xml(
        f'<w:tcBorders {nsdecls("w")}>'
        f'<w:left w:val="single" w:sz="18" w:space="0" w:color="{border_hex}"/>'
        f'<w:top w:val="single" w:sz="4" w:space="0" w:color="{BORDER_HEX}"/>'
        f'<w:right w:val="single" w:sz="4" w:space="0" w:color="{BORDER_HEX}"/>'
        f'<w:bottom w:val="single" w:sz="4" w:space="0" w:color="{BORDER_HEX}"/>'
        f"</w:tcBorders>"
    )
    tcPr.append(tcBorders)
    p = cell.paragraphs[0]
    p.paragraph_format.line_spacing = 1.35
    p.paragraph_format.space_before = Pt(0)
    p.paragraph_format.space_after = Pt(4)
    rt = p.add_run(title)
    rt.bold = True
    rt.font.name = "Times New Roman"
    rt.font.size = Pt(11)
    rt.font.color.rgb = TEAL_RGB
    p2 = cell.add_paragraph()
    p2.paragraph_format.line_spacing = 1.35
    p2.paragraph_format.space_before = Pt(0)
    p2.paragraph_format.space_after = Pt(0)
    add_inline_markdown_runs(p2, body, font_size=10.5)


# ---------------------------------------------------------------------------
# Inline Markdown Parser (Clean Medical Manuscript Typography — Zero Raw Backticks)
# ---------------------------------------------------------------------------
# Proper non-greedy parser supporting nested *italic* inside **bold** (e.g. **15 / 2.25× / *P* = 0.00101**)
INLINE_TOKEN_RE = re.compile(
    r"(\*\*\*(?:(?!\*\*\*).)+?\*\*\*|\*\*(?:(?!\*\*).)+?\*\*|\*(?:(?!\*).)+?\*|`[^`]+?`|\\\*)"
)


def add_inline_markdown_runs(
    paragraph,
    text: str,
    font_name: str = "Times New Roman",
    font_size: float = 11.5,
    base_color: RGBColor = BODY_RGB,
    base_bold: bool = False,
    base_italic: bool = False,
) -> None:
    pos = 0
    for m in INLINE_TOKEN_RE.finditer(text):
        if m.start() > pos:
            r = paragraph.add_run(text[pos : m.start()])
            r.font.name = font_name
            r.font.size = Pt(font_size)
            r.font.color.rgb = base_color
            r.bold = base_bold
            r.italic = base_italic
        tok = m.group(0)
        if tok == r"\*":
            r = paragraph.add_run("*")
            r.font.name = font_name
            r.font.size = Pt(font_size)
            r.font.color.rgb = base_color
            r.bold = base_bold
            r.italic = base_italic
        elif tok.startswith("***") and tok.endswith("***"):
            inner = tok[3:-3]
            add_inline_markdown_runs(paragraph, inner, font_name, font_size, base_color, True, True)
        elif tok.startswith("**") and tok.endswith("**"):
            inner = tok[2:-2]
            add_inline_markdown_runs(paragraph, inner, font_name, font_size, base_color, True, base_italic)
        elif tok.startswith("*") and tok.endswith("*"):
            inner = tok[1:-1]
            add_inline_markdown_runs(paragraph, inner, font_name, font_size, base_color, base_bold, True)
        elif tok.startswith("`") and tok.endswith("`"):
            inner = tok[1:-1]
            # Human gene symbols -> italic per HGNC; model/dataset IDs or numbers -> clean prose font
            is_gene = inner in GENE_SYMBOLS
            r = paragraph.add_run(inner)
            r.font.name = font_name
            r.font.size = Pt(font_size)
            r.font.color.rgb = base_color
            r.bold = base_bold
            r.italic = True if is_gene else base_italic
        pos = m.end()
    if pos < len(text):
        r = paragraph.add_run(text[pos:])
        r.font.name = font_name
        r.font.size = Pt(font_size)
        r.font.color.rgb = base_color
        r.bold = base_bold
        r.italic = base_italic


def inline_md_to_html(text: str) -> str:
    """Convert inline markdown (**bold**, *italic*, `code/gene`) to crisp publication HTML."""
    out = []
    pos = 0
    for m in INLINE_TOKEN_RE.finditer(text):
        if m.start() > pos:
            out.append(html_lib.escape(text[pos : m.start()]))
        tok = m.group(0)
        if tok == r"\*":
            out.append("*")
        elif tok.startswith("***") and tok.endswith("***"):
            out.append(f"<strong><em>{inline_md_to_html(tok[3:-3])}</em></strong>")
        elif tok.startswith("**") and tok.endswith("**"):
            out.append(f"<strong>{inline_md_to_html(tok[2:-2])}</strong>")
        elif tok.startswith("*") and tok.endswith("*"):
            out.append(f"<em>{inline_md_to_html(tok[1:-1])}</em>")
        elif tok.startswith("`") and tok.endswith("`"):
            inner = tok[1:-1]
            if inner in GENE_SYMBOLS:
                out.append(f"<em>{html_lib.escape(inner)}</em>")
            elif inner.startswith("http") or "/" in inner or inner.startswith("GSE") or inner.startswith("OBA_") or inner.startswith("MONDO_") or inner.startswith("dea717"):
                out.append(f'<span class="id-tok">{html_lib.escape(inner)}</span>')
            else:
                out.append(html_lib.escape(inner))
        pos = m.end()
    if pos < len(text):
        out.append(html_lib.escape(text[pos:]))
    return "".join(out)


def parse_md_table(lines: list[str]) -> tuple[list[str], list[list[str]]]:
    rows = []
    for ln in lines:
        s = ln.strip()
        if not s.startswith("|"):
            continue
        cells = [c.strip() for c in s.strip("|").split("|")]
        if all(re.fullmatch(r":?-{2,}:?", c.replace(" ", "")) for c in cells):
            continue
        rows.append(cells)
    return rows[0], rows[1:]


def add_styled_word_table(
    doc: Document,
    headers: list[str],
    rows: list[list[str]],
    col_widths: list[float] | None = None,
    font_size: float = 8.5,
) -> None:
    tbl = doc.add_table(rows=len(rows) + 1, cols=len(headers))
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    tbl.autofit = False
    tblPr = tbl._tbl.tblPr
    tblPr.append(parse_xml(f'<w:tblLayout {nsdecls("w")} w:type="fixed"/>'))
    if col_widths:
        tblW = parse_xml(f'<w:tblW {nsdecls("w")} w:w="{int(sum(col_widths)*1440)}" w:type="dxa"/>')
        tblPr.append(tblW)
        for j, w_in in enumerate(col_widths):
            tbl.columns[j].width = Inches(w_in)
    set_table_borders(tbl)

    # Header row
    hdr_row = tbl.rows[0]
    set_row_header(hdr_row)
    set_row_cant_split(hdr_row)
    for j, h in enumerate(headers):
        cell = hdr_row.cells[j]
        if col_widths:
            cell.width = Inches(col_widths[j])
        cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
        set_cell_shading(cell, NAVY_HEX)
        set_cell_margins(cell, top=80, bottom=80, left=70, right=70)
        p = cell.paragraphs[0]
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(0)
        p.paragraph_format.line_spacing = 1.1
        add_inline_markdown_runs(p, h, font_name="Arial", font_size=font_size, base_color=WHITE_RGB, base_bold=True)

    # Body rows
    for i, rdata in enumerate(rows):
        row = tbl.rows[i + 1]
        set_row_cant_split(row)
        bg = ALT_ROW_HEX if i % 2 == 1 else "FFFFFF"
        for j, val in enumerate(rdata):
            cell = row.cells[j]
            if col_widths:
                cell.width = Inches(col_widths[j])
            cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
            if bg != "FFFFFF":
                set_cell_shading(cell, bg)
            set_cell_margins(cell, top=60, bottom=60, left=70, right=70)
            p = cell.paragraphs[0]
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(0)
            p.paragraph_format.line_spacing = 1.12
            add_inline_markdown_runs(p, val, font_name="Arial", font_size=font_size, base_color=BODY_RGB)


# ---------------------------------------------------------------------------
# Parse Manuscript Markdown into Structured Sections
# ---------------------------------------------------------------------------
def parse_manuscript_sections(md_text: str) -> dict[str, str]:
    lines = md_text.splitlines()
    title = lines[0].lstrip("# ").strip()
    sections: dict[str, str] = {"_title": title}
    cur = "_header"
    buf: list[str] = []
    for ln in lines[1:]:
        if ln.startswith("## "):
            sections[cur] = "\n".join(buf).strip()
            cur = ln[3:].strip()
            buf = []
        else:
            buf.append(ln)
    sections[cur] = "\n".join(buf).strip()
    return sections


def split_blocks(section_text: str) -> list[tuple[str, object]]:
    """Split markdown section text into typed blocks: h3, p, bullet, numbered, table, img, note."""
    blocks: list[tuple[str, object]] = []
    lines = section_text.splitlines()
    i = 0
    while i < len(lines):
        ln = lines[i].rstrip()
        s = ln.strip()
        if not s or s == "---":
            i += 1
            continue
        if s.startswith("!["):
            m = re.match(r"!\[(.*?)\]\((.*?)\)", s)
            if m:
                blocks.append(("img", (m.group(1), m.group(2))))
            i += 1
            continue
        if s.startswith("### "):
            blocks.append(("h3", s[4:].strip()))
            i += 1
            continue
        if s.startswith("|"):
            tlines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                tlines.append(lines[i])
                i += 1
            blocks.append(("table", parse_md_table(tlines)))
            continue
        if s.startswith("* ") or s.startswith("- "):
            items = []
            while i < len(lines) and (lines[i].strip().startswith("* ") or lines[i].strip().startswith("- ")):
                items.append(lines[i].strip()[2:].strip())
                i += 1
            blocks.append(("bullet", items))
            continue
        if re.match(r"^\d+\.\s+", s):
            items = []
            while i < len(lines) and re.match(r"^\d+\.\s+", lines[i].strip()):
                items.append(re.sub(r"^\d+\.\s+", "", lines[i].strip()))
                i += 1
            blocks.append(("numbered", items))
            continue
        # Paragraph (accumulate until blank line or structural marker)
        plines = [s]
        i += 1
        while i < len(lines):
            nxt = lines[i].strip()
            if (
                not nxt
                or nxt == "---"
                or nxt.startswith("### ")
                or nxt.startswith("|")
                or nxt.startswith("![")
                or nxt.startswith("* ")
                or nxt.startswith("- ")
                or re.match(r"^\d+\.\s+", nxt)
            ):
                break
            plines.append(nxt)
            i += 1
        blocks.append(("p", " ".join(plines)))
    return blocks


# ---------------------------------------------------------------------------
# 1. Build Editorial Manager Word Manuscript (.docx)
# ---------------------------------------------------------------------------
def build_kir_manuscript_docx(sections: dict[str, str], out_path: Path) -> None:
    doc = Document()
    sec = doc.sections[0]
    sec.page_width = Inches(8.5)
    sec.page_height = Inches(11.0)
    sec.top_margin = Inches(1.0)
    sec.bottom_margin = Inches(1.0)
    sec.left_margin = Inches(1.0)
    sec.right_margin = Inches(1.0)
    sec.different_first_page_header_footer = True
    enable_continuous_line_numbers(sec)
    add_running_header(sec, "CellGemma Audit and Vorinostat in Cisplatin AKI")
    add_page_number_footer(sec)

    # Normal style defaults
    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(11.5)
    normal.font.color.rgb = BODY_RGB

    # --- PAGE 1: TITLE PAGE ---
    p_type = doc.add_paragraph()
    p_type.paragraph_format.space_before = Pt(0)
    p_type.paragraph_format.space_after = Pt(10)
    rt = p_type.add_run("ORIGINAL ARTICLE  |  KIDNEY INTERNATIONAL REPORTS")
    rt.font.name = "Arial"
    rt.font.size = Pt(9.5)
    rt.font.bold = True
    rt.font.color.rgb = TEAL_RGB

    p_title = doc.add_paragraph()
    p_title.paragraph_format.space_before = Pt(4)
    p_title.paragraph_format.space_after = Pt(16)
    p_title.paragraph_format.line_spacing = 1.25
    r_ti = p_title.add_run(sections["_title"])
    r_ti.font.name = "Times New Roman"
    r_ti.font.size = Pt(17)
    r_ti.font.bold = True
    r_ti.font.color.rgb = NAVY_RGB
    add_bottom_border_to_paragraph(p_title, TEAL_HEX, sz=14)

    for line in sections["_header"].splitlines():
        s = line.strip()
        if not s or s == "---":
            continue
        p = doc.add_paragraph()
        p.paragraph_format.space_before = Pt(4)
        p.paragraph_format.space_after = Pt(6)
        p.paragraph_format.line_spacing = 1.35
        add_inline_markdown_runs(p, s, font_size=11)

    doc.add_page_break()

    # --- PAGE 2: STRUCTURED ABSTRACT & TRANSLATIONAL STATEMENT ---
    def add_h1(text: str, page_break_before: bool = False) -> None:
        if page_break_before:
            doc.add_page_break()
        p = doc.add_paragraph()
        p.paragraph_format.space_before = Pt(14 if not page_break_before else 0)
        p.paragraph_format.space_after = Pt(6)
        p.paragraph_format.keep_with_next = True
        r = p.add_run(text)
        r.font.name = "Arial"
        r.font.size = Pt(12.5)
        r.font.bold = True
        r.font.color.rgb = NAVY_RGB
        add_bottom_border_to_paragraph(p, BORDER_HEX, sz=6)

    def add_h2(text: str) -> None:
        p = doc.add_paragraph()
        p.paragraph_format.space_before = Pt(10)
        p.paragraph_format.space_after = Pt(4)
        p.paragraph_format.keep_with_next = True
        r = p.add_run(text)
        r.font.name = "Arial"
        r.font.size = Pt(11)
        r.font.bold = True
        r.font.color.rgb = TEAL_RGB

    add_h1("Abstract")
    for btype, bval in split_blocks(sections["Abstract"]):
        if btype == "p":
            p = doc.add_paragraph()
            p.paragraph_format.line_spacing = 1.32
            p.paragraph_format.space_after = Pt(4)
            add_inline_markdown_runs(p, str(bval), font_size=10.5)

    p_sp = doc.add_paragraph()
    p_sp.paragraph_format.space_before = Pt(2)
    p_sp.paragraph_format.space_after = Pt(2)
    add_shaded_box_paragraph(doc, "Translational Statement", sections["Translational Statement"].replace("---", "").strip())

    doc.add_page_break()

    # --- MAIN TEXT: INTRODUCTION, METHODS, RESULTS, DISCUSSION, BACK MATTER ---
    for sec_name in ("Introduction", "Methods", "Results", "Discussion", "Back Matter"):
        add_h1("Disclosure, Data Availability, and Author Information" if sec_name == "Back Matter" else sec_name)
        for btype, bval in split_blocks(sections[sec_name]):
            if btype == "img":
                # Editorial Manager requires separate figure files; insert clean placement callout
                alt, _ = bval
                p = doc.add_paragraph()
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                p.paragraph_format.space_before = Pt(6)
                p.paragraph_format.space_after = Pt(8)
                fig_num = alt.split(".")[0]
                r = p.add_run(f"[Insert {fig_num} near here — uploaded as standalone 300-DPI file]")
                r.font.name = "Arial"
                r.font.size = Pt(9.5)
                r.font.italic = True
                r.font.color.rgb = SLATE_RGB
            elif btype == "h3":
                add_h2(str(bval))
            elif btype == "p":
                p = doc.add_paragraph()
                p.paragraph_format.line_spacing = 1.5
                p.paragraph_format.space_after = Pt(6)
                add_inline_markdown_runs(p, str(bval), font_size=11.5)
            elif btype == "bullet":
                for item in bval:
                    p = doc.add_paragraph(style="List Bullet")
                    p.paragraph_format.line_spacing = 1.4
                    p.paragraph_format.space_after = Pt(4)
                    add_inline_markdown_runs(p, item, font_size=11)
            elif btype == "numbered":
                for idx, item in enumerate(bval, 1):
                    p = doc.add_paragraph()
                    p.paragraph_format.left_indent = Inches(0.28)
                    p.paragraph_format.first_line_indent = Inches(-0.22)
                    p.paragraph_format.line_spacing = 1.4
                    p.paragraph_format.space_after = Pt(4)
                    r = p.add_run(f"{idx}. ")
                    r.bold = True
                    r.font.name = "Times New Roman"
                    r.font.size = Pt(11.5)
                    add_inline_markdown_runs(p, item, font_size=11.5)

    # --- REFERENCES ---
    add_h1("References", page_break_before=True)
    for btype, bval in split_blocks(sections["References"]):
        if btype == "numbered":
            for idx, item in enumerate(bval, 1):
                p = doc.add_paragraph()
                p.paragraph_format.left_indent = Inches(0.32)
                p.paragraph_format.first_line_indent = Inches(-0.32)
                p.paragraph_format.line_spacing = 1.25
                p.paragraph_format.space_after = Pt(4)
                r = p.add_run(f"{idx}. ")
                r.font.name = "Times New Roman"
                r.font.size = Pt(10)
                r.bold = True
                add_inline_markdown_runs(p, item, font_size=10)

    # --- TABLES (Each Table cleanly paced with zero mid-word wrapping) ---
    add_h1("Tables", page_break_before=True)
    table_widths = [
        [0.82, 1.00, 0.58, 1.10, 0.85, 0.85, 0.58, 0.72],           # Table 1 (8 cols = 6.50 in)
        [0.82, 0.65, 1.05, 1.05, 0.78, 2.15],                       # Table 2 (6 cols = 6.50 in)
        [0.64, 1.08, 0.72, 0.44, 0.88, 0.88, 0.52, 0.54, 0.80],     # Table 3 (9 cols = 6.50 in, zero mid-word split!)
    ]
    t_idx = 0
    for btype, bval in split_blocks(sections["Tables"]):
        if btype == "h3":
            if t_idx > 0:
                doc.add_page_break()
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(4)
            p.paragraph_format.space_after = Pt(5)
            p.paragraph_format.keep_with_next = True
            r = p.add_run(str(bval))
            r.font.name = "Arial"
            r.font.size = Pt(10.5)
            r.font.bold = True
            r.font.color.rgb = NAVY_RGB
        elif btype == "table":
            headers, rows = bval
            cw = table_widths[t_idx] if t_idx < len(table_widths) else None
            fs = 7.5 if t_idx == 2 else 8.0
            add_styled_word_table(doc, headers, rows, col_widths=cw, font_size=fs)
            t_idx += 1
        elif btype == "p":
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(4)
            p.paragraph_format.space_after = Pt(8)
            p.paragraph_format.line_spacing = 1.15
            add_inline_markdown_runs(p, str(bval), font_size=8.8, base_color=SLATE_RGB)

    # --- FIGURE LEGENDS ---
    add_h1("Figure Legends", page_break_before=True)
    fig_file_map = {
        "results/cisprotect_triangulation_figure.png": "Figure_1.tiff",
        "results/kpmp_2x2_ablation_figure.png": "Figure_2.tiff",
        "results/kpmp_10donor_and_rescue_final_figure.png": "Figure_3.tiff",
        "results/orthogonal_genetics_and_synergy_figure.png": "Figure_4.tiff",
    }
    for btype, bval in split_blocks(sections["Figure Legends"]):
        if btype == "bullet":
            for item in bval:
                clean_item = item
                for old_p, new_p in fig_file_map.items():
                    clean_item = clean_item.replace(f"High-resolution 300-DPI file: `{old_p}`", f"Uploaded standalone 300-DPI file: `{new_p}`")
                p = doc.add_paragraph()
                p.paragraph_format.line_spacing = 1.35
                p.paragraph_format.space_after = Pt(8)
                add_inline_markdown_runs(p, clean_item, font_size=10.5)

    doc.save(out_path)
    print(f"Saved Editorial Manager DOCX: {out_path}")


# ---------------------------------------------------------------------------
# 2. Build Cover Letter (.docx & .pdf)
# ---------------------------------------------------------------------------
def build_cover_letter(md_path: Path, docx_out: Path, pdf_out: Path) -> None:
    text = md_path.read_text()
    doc = Document()
    sec = doc.sections[0]
    sec.top_margin = Inches(0.55)
    sec.bottom_margin = Inches(0.55)
    sec.left_margin = Inches(0.75)
    sec.right_margin = Inches(0.75)

    # Clean institutional letterhead
    p_lh = doc.add_paragraph()
    p_lh.paragraph_format.space_after = Pt(1)
    r1 = p_lh.add_run("Shams Ur Rehman")
    r1.font.name = "Arial"
    r1.font.size = Pt(12)
    r1.font.bold = True
    r1.font.color.rgb = NAVY_RGB

    p_sub = doc.add_paragraph()
    p_sub.paragraph_format.space_after = Pt(6)
    r2 = p_sub.add_run("Consultant Nephrologist  |  Southend University Hospital, Mid and South Essex NHS Trust  |  shamsburki@gmail.com  |  ORCID: 0000-0002-7948-5391")
    r2.font.name = "Arial"
    r2.font.size = Pt(8.5)
    r2.font.color.rgb = SLATE_RGB
    add_bottom_border_to_paragraph(p_sub, TEAL_HEX, sz=10)

    lines = text.splitlines()[1:]  # skip markdown header line
    for ln in lines:
        s = ln.strip()
        if not s:
            continue
        if s.startswith("- "):
            p = doc.add_paragraph(style="List Bullet")
            p.paragraph_format.left_indent = Inches(0.38)
            p.paragraph_format.line_spacing = 1.08
            p.paragraph_format.space_after = Pt(2)
            add_inline_markdown_runs(p, s[2:], font_size=9.1)
        elif re.match(r"^\d+\.\s+", s):
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Inches(0.20)
            p.paragraph_format.first_line_indent = Inches(-0.20)
            p.paragraph_format.line_spacing = 1.10
            p.paragraph_format.space_after = Pt(3)
            add_inline_markdown_runs(p, s, font_size=9.3)
        else:
            p = doc.add_paragraph()
            p.paragraph_format.line_spacing = 1.12
            p.paragraph_format.space_after = Pt(3.5)
            add_inline_markdown_runs(p, s, font_size=9.4)

    doc.save(docx_out)
    subprocess.run([SOFFICE_BIN, "--headless", "--convert-to", "pdf", "--outdir", str(pdf_out.parent), str(docx_out)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    print(f"Saved Cover Letter DOCX & PDF: {docx_out} / {pdf_out}")


# ---------------------------------------------------------------------------
# 3. Build Combined STROBE + TRIPOD+AI Checklist (.docx & .pdf, Landscape)
# ---------------------------------------------------------------------------
def build_checklist(md_path: Path, docx_out: Path, pdf_out: Path) -> None:
    text = md_path.read_text()
    doc = Document()
    sec = doc.sections[0]
    sec.orientation = WD_ORIENT.LANDSCAPE
    sec.page_width = Inches(11.0)
    sec.page_height = Inches(8.5)
    sec.top_margin = Inches(0.65)
    sec.bottom_margin = Inches(0.65)
    sec.left_margin = Inches(0.65)
    sec.right_margin = Inches(0.65)
    add_page_number_footer(sec, "Combined STROBE & TRIPOD+AI Reporting Checklist — Rehman (2026)")

    lines = text.splitlines()
    title = lines[0].lstrip("# ").strip()
    p_t = doc.add_paragraph()
    p_t.paragraph_format.space_after = Pt(6)
    rt = p_t.add_run(title)
    rt.font.name = "Arial"
    rt.font.size = Pt(14)
    rt.font.bold = True
    rt.font.color.rgb = NAVY_RGB
    add_bottom_border_to_paragraph(p_t, TEAL_HEX, sz=12)

    i = 1
    while i < len(lines):
        s = lines[i].strip()
        if not s or s == "---":
            i += 1
            continue
        if s.startswith("> "):
            add_shaded_box_paragraph(doc, "Reporting Scope", s[2:].replace("**Scope Note:**", "").strip(), fill_hex="F8FAFC", border_hex=NAVY_HEX)
            i += 1
            continue
        if s.startswith("## "):
            if "Part 2" in s:
                doc.add_page_break()
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(8)
            p.paragraph_format.space_after = Pt(4)
            p.paragraph_format.keep_with_next = True
            r = p.add_run(s[3:].strip())
            r.font.name = "Arial"
            r.font.size = Pt(11.5)
            r.font.bold = True
            r.font.color.rgb = TEAL_RGB
            i += 1
            continue
        if s.startswith("|"):
            tlines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                tlines.append(lines[i])
                i += 1
            headers, rows = parse_md_table(tlines)
            add_styled_word_table(doc, headers, rows, col_widths=[0.65, 2.55, 0.85, 5.65], font_size=8.2)
            continue
        p = doc.add_paragraph()
        p.paragraph_format.space_after = Pt(3)
        p.paragraph_format.line_spacing = 1.2
        add_inline_markdown_runs(p, s, font_name="Arial", font_size=9.2)
        i += 1

    doc.save(docx_out)
    subprocess.run([SOFFICE_BIN, "--headless", "--convert-to", "pdf", "--outdir", str(pdf_out.parent), str(docx_out)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    print(f"Saved STROBE+TRIPOD-AI Checklist DOCX & PDF: {docx_out} / {pdf_out}")


# ---------------------------------------------------------------------------
# 4. Build Publication-Grade bioRxiv Preprint PDF via Chrome Headless
# ---------------------------------------------------------------------------
def img_to_data_uri(path: Path) -> str:
    b64 = base64.b64encode(path.read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def build_biorxiv_pdf(sections: dict[str, str], pdf_out: Path) -> None:
    fig_map = {
        "Figure 1": (RES_DIR / "cisprotect_triangulation_figure.png", ""),
        "Figure 2": (RES_DIR / "kpmp_2x2_ablation_figure.png", ""),
        "Figure 3": (RES_DIR / "kpmp_10donor_and_rescue_final_figure.png", ""),
        "Figure 4": (RES_DIR / "orthogonal_genetics_and_synergy_figure.png", ""),
    }
    # Extract full captions from Figure Legends section
    for btype, bval in split_blocks(sections["Figure Legends"]):
        if btype == "bullet":
            for item in bval:
                for k in fig_map:
                    if item.startswith(f"**{k}."):
                        # Strip trailing "(High-resolution 300-DPI file: ...)" note for clean preprint caption
                        clean_cap = re.sub(r"\s*\*\(High-resolution 300-DPI file:.*?\)\*", "", item)
                        fig_map[k] = (fig_map[k][0], clean_cap)

    def render_section_html(sec_text: str) -> str:
        parts = []
        for btype, bval in split_blocks(sec_text):
            if btype == "h3":
                parts.append(f"<h3>{inline_md_to_html(str(bval))}</h3>")
            elif btype == "p":
                parts.append(f"<p>{inline_md_to_html(str(bval))}</p>")
            elif btype == "bullet":
                lis = "".join(f"<li>{inline_md_to_html(it)}</li>" for it in bval)
                parts.append(f"<ul>{lis}</ul>")
            elif btype == "numbered":
                lis = "".join(f"<li>{inline_md_to_html(it)}</li>" for it in bval)
                parts.append(f"<ol>{lis}</ol>")
            elif btype == "table":
                headers, rows = bval
                ths = "".join(f"<th>{inline_md_to_html(h)}</th>" for h in headers)
                trs = []
                for rdata in rows:
                    tds = "".join(f"<td>{inline_md_to_html(c)}</td>" for c in rdata)
                    trs.append(f"<tr>{tds}</tr>")
                parts.append(f'<table><thead><tr>{ths}</tr></thead><tbody>{"".join(trs)}</tbody></table>')
            elif btype == "img":
                alt, _ = bval
                fkey = alt.split(".")[0].strip()
                fpath, cap = fig_map.get(fkey, (None, alt))
                if fpath and fpath.exists():
                    uri = img_to_data_uri(fpath)
                    parts.append(
                        f'<figure class="pub-fig">'
                        f'<img src="{uri}" alt="{html_lib.escape(fkey)}"/>'
                        f'<figcaption>{inline_md_to_html(cap)}</figcaption>'
                        f"</figure>"
                    )
        return "\n".join(parts)

    # Render tables section with clean table wrappers
    tables_html_parts = []
    tblocks = split_blocks(sections["Tables"])
    idx = 0
    while idx < len(tblocks):
        if tblocks[idx][0] == "h3":
            title_h = inline_md_to_html(str(tblocks[idx][1]))
            tbl_html = ""
            note_html = ""
            if idx + 1 < len(tblocks) and tblocks[idx + 1][0] == "table":
                headers, rows = tblocks[idx + 1][1]
                ths = "".join(f"<th>{inline_md_to_html(h)}</th>" for h in headers)
                trs = "".join("<tr>" + "".join(f"<td>{inline_md_to_html(c)}</td>" for c in r) + "</tr>" for r in rows)
                tbl_html = f"<table><thead><tr>{ths}</tr></thead><tbody>{trs}</tbody></table>"
                idx += 1
            if idx + 1 < len(tblocks) and tblocks[idx + 1][0] == "p":
                note_html = f'<p class="tbl-note">{inline_md_to_html(str(tblocks[idx + 1][1]))}</p>'
                idx += 1
            tables_html_parts.append(f'<div class="tbl-block"><div class="tbl-title">{title_h}</div>{tbl_html}{note_html}</div>')
        idx += 1

    ga_uri = img_to_data_uri(SUB_DIR / "Graphical_Abstract.png")

    html_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<title>{html_lib.escape(sections["_title"])}</title>
<style>
  @page {{
    size: letter portrait;
    margin: 0.72in 0.72in 0.76in 0.72in;
    @top-left {{
      content: "bioRxiv Preprint  |  Original Research";
      font-family: -apple-system, Helvetica, Arial, sans-serif;
      font-size: 7.5pt;
      color: #64748b;
    }}
    @top-right {{
      content: "Rehman (2026) — CellGemma Audit and Vorinostat in Cisplatin AKI";
      font-family: -apple-system, Helvetica, Arial, sans-serif;
      font-size: 7.5pt;
      font-style: italic;
      color: #64748b;
    }}
    @bottom-center {{
      content: "Page " counter(page) " of " counter(pages);
      font-family: -apple-system, Helvetica, Arial, sans-serif;
      font-size: 8pt;
      color: #475569;
    }}
  }}
  @page :first {{
    @top-left {{ content: none; }}
    @top-right {{ content: none; }}
  }}
  body {{
    font-family: "Georgia", "Times New Roman", serif;
    font-size: 9.8pt;
    line-height: 1.44;
    color: #111827;
    margin: 0;
  }}
  .banner {{
    display: flex;
    justify-content: space-between;
    align-items: center;
    border-bottom: 2.5px solid #0f766e;
    padding-bottom: 6px;
    margin-bottom: 12px;
    font-family: -apple-system, Helvetica, Arial, sans-serif;
    font-size: 8pt;
    font-weight: 700;
    letter-spacing: 0.04em;
    color: #0f766e;
    text-transform: uppercase;
  }}
  h1.title {{
    font-family: -apple-system, Helvetica, Arial, sans-serif;
    font-size: 16.5pt;
    line-height: 1.24;
    font-weight: 800;
    color: #0f172a;
    margin: 0 0 10px 0;
  }}
  .author-block {{
    font-family: -apple-system, Helvetica, Arial, sans-serif;
    font-size: 9.2pt;
    line-height: 1.42;
    color: #334155;
    margin-bottom: 12px;
  }}
  .author-name {{
    font-size: 10.8pt;
    font-weight: 700;
    color: #0f172a;
  }}
  .abstract-box {{
    background: #f8fafc;
    border: 1px solid #cbd5e1;
    border-left: 4px solid #0f172a;
    border-radius: 4px;
    padding: 11px 14px;
    margin: 10px 0 12px 0;
    font-size: 9.2pt;
    line-height: 1.40;
  }}
  .abstract-box h2 {{
    margin: 0 0 6px 0;
    font-size: 10.5pt;
    border: none;
    padding: 0;
    color: #0f172a;
  }}
  .abstract-box p {{
    margin: 0 0 5px 0;
    text-align: justify;
  }}
  .abstract-box p:last-child {{
    margin-bottom: 0;
  }}
  .trans-box {{
    background: #f0fdfa;
    border: 1px solid #99f6e4;
    border-left: 4px solid #0f766e;
    border-radius: 4px;
    padding: 9px 13px;
    margin: 0 0 14px 0;
    font-size: 9.0pt;
    line-height: 1.38;
  }}
  .trans-title {{
    font-family: -apple-system, Helvetica, Arial, sans-serif;
    font-weight: 700;
    font-size: 8.8pt;
    text-transform: uppercase;
    letter-spacing: 0.04em;
    color: #0f766e;
    margin-bottom: 3px;
  }}
  h2 {{
    font-family: -apple-system, Helvetica, Arial, sans-serif;
    font-size: 12pt;
    font-weight: 800;
    color: #0f172a;
    border-bottom: 1.2px solid #cbd5e1;
    padding-bottom: 3px;
    margin: 16px 0 7px 0;
    break-after: avoid;
    page-break-after: avoid;
  }}
  h3 {{
    font-family: -apple-system, Helvetica, Arial, sans-serif;
    font-size: 10.2pt;
    font-weight: 700;
    color: #0f766e;
    margin: 11px 0 4px 0;
    break-after: avoid;
    page-break-after: avoid;
  }}
  p {{
    margin: 0 0 7px 0;
    text-align: justify;
    hyphens: auto;
  }}
  ul, ol {{
    margin: 4px 0 8px 0;
    padding-left: 20px;
  }}
  li {{
    margin-bottom: 4px;
    text-align: justify;
  }}
  .id-tok {{
    font-family: "Menlo", "Courier New", monospace;
    font-size: 8.4pt;
    color: #1e293b;
  }}
  figure.pub-fig {{
    margin: 12px 0 14px 0;
    padding: 8px;
    border: 1px solid #e2e8f0;
    border-radius: 4px;
    background: #ffffff;
    break-inside: avoid;
    page-break-inside: avoid;
  }}
  figure.pub-fig img {{
    width: 100%;
    height: auto;
    display: block;
    margin-bottom: 6px;
  }}
  figure.pub-fig figcaption {{
    font-family: -apple-system, Helvetica, Arial, sans-serif;
    font-size: 8.0pt;
    line-height: 1.36;
    color: #334155;
    text-align: left;
  }}
  .tbl-block {{
    margin: 12px 0 14px 0;
    break-inside: avoid;
    page-break-inside: avoid;
  }}
  .tbl-title {{
    font-family: -apple-system, Helvetica, Arial, sans-serif;
    font-size: 9.2pt;
    font-weight: 700;
    color: #0f172a;
    margin-bottom: 5px;
  }}
  table {{
    width: 100%;
    border-collapse: collapse;
    font-family: -apple-system, Helvetica, Arial, sans-serif;
    font-size: 7.3pt;
    line-height: 1.28;
    margin-bottom: 4px;
  }}
  thead {{
    display: table-header-group;
  }}
  th {{
    background: #0f172a;
    color: #ffffff;
    font-weight: 700;
    text-align: left;
    padding: 5px 5px;
    border-bottom: 1.5px solid #0f172a;
  }}
  td {{
    padding: 4.5px 5px;
    border-bottom: 0.6px solid #cbd5e1;
    vertical-align: top;
    color: #111827;
  }}
  tbody tr:nth-child(even) {{
    background: #f8fafc;
  }}
  .tbl-note {{
    font-family: -apple-system, Helvetica, Arial, sans-serif;
    font-size: 7.4pt;
    color: #475569;
    line-height: 1.32;
    text-align: left;
    margin-top: 3px;
  }}
  .refs ol {{
    font-size: 8.4pt;
    line-height: 1.35;
    padding-left: 20px;
  }}
  .refs li {{
    margin-bottom: 3.5px;
  }}
  .backmatter p {{
    font-size: 8.8pt;
    line-height: 1.38;
    margin-bottom: 4.5px;
  }}
</style>
</head>
<body>
  <div class="banner">
    <span>Original Article  •  Onconephrology &amp; Computational Medicine</span>
    <span>Prepared for Kidney International Reports &amp; bioRxiv</span>
  </div>
  <h1 class="title">{html_lib.escape(sections["_title"])}</h1>
  <div class="author-block">
    <div class="author-name">Shams Ur Rehman<sup>1,*</sup></div>
    <div><sup>1</sup>Southend University Hospital, Mid and South Essex NHS Trust</div>
    <div><sup>*</sup>Correspondence: Shams Ur Rehman, Consultant Nephrologist; shamsburki@gmail.com &nbsp;|&nbsp; ORCID: https://orcid.org/0000-0002-7948-5391</div>
    <div style="color:#64748b; font-size:8.2pt; margin-top:2px;">Running Title: CellGemma Audit and Vorinostat in Cisplatin AKI &nbsp;|&nbsp; December 5, 2026</div>
  </div>

  <div class="abstract-box">
    <h2>Abstract</h2>
    {render_section_html(sections["Abstract"])}
  </div>

  <div class="trans-box">
    <div class="trans-title">Translational Statement</div>
    <div>{inline_md_to_html(sections["Translational Statement"].replace("---", "").strip())}</div>
  </div>

  <figure class="pub-fig">
    <img src="{ga_uri}" alt="Graphical Abstract"/>
    <figcaption><strong>Graphical Abstract.</strong> Summary of the five-phase operating envelope audit of <em>google/cellgemma-e4b</em> across adult human KPMP proximal tubules and six-pillar orthogonal triangulation crowning biomarker-stratified (<em>HAVCR1</em>-high) vorinostat as a dual-compartment cisplatin nephroprotectant.</figcaption>
  </figure>

  <h2>Introduction</h2>
  {render_section_html(sections["Introduction"])}

  <h2>Methods</h2>
  {render_section_html(sections["Methods"])}

  <h2>Results</h2>
  {render_section_html(sections["Results"])}

  <h2>Tables</h2>
  {"".join(tables_html_parts)}

  <h2>Discussion</h2>
  {render_section_html(sections["Discussion"])}

  <h2>Disclosure, Data Availability, and Author Information</h2>
  <div class="backmatter">
    {render_section_html(sections["Back Matter"])}
  </div>

  <h2>References</h2>
  <div class="refs">
    {render_section_html(sections["References"])}
  </div>
</body>
</html>
"""
    html_tmp = SUB_DIR / "_biorxiv_preprint_source.html"
    html_tmp.write_text(html_doc, encoding="utf-8")
    subprocess.run(
        [
            CHROME_BIN,
            "--headless=new",
            "--disable-gpu",
            "--no-sandbox",
            "--no-pdf-header-footer",
            f"--print-to-pdf={pdf_out}",
            html_tmp.as_uri(),
        ],
        check=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    html_tmp.unlink(missing_ok=True)
    print(f"Saved publication-grade bioRxiv Preprint PDF: {pdf_out}")


def main() -> None:
    # 0. Export 300-DPI RGB LZW TIFF + PDF standalone figures (KI Reports requires NO PNG!)
    from PIL import Image

    fig_sources = {
        "Figure_1": RES_DIR / "cisprotect_triangulation_figure.png",
        "Figure_2": RES_DIR / "kpmp_2x2_ablation_figure.png",
        "Figure_3": RES_DIR / "kpmp_10donor_and_rescue_final_figure.png",
        "Figure_4": RES_DIR / "orthogonal_genetics_and_synergy_figure.png",
        "Graphical_Abstract": SUB_DIR / "Graphical_Abstract.png",
    }
    for stem, src in fig_sources.items():
        with Image.open(src) as im:
            if im.mode in ("RGBA", "LA"):
                bg = Image.new("RGB", im.size, (255, 255, 255))
                bg.paste(im, mask=im.split()[-1])
                rgb = bg
            else:
                rgb = im.convert("RGB")
            rgb.save(SUB_DIR / f"{stem}.tiff", format="TIFF", compression="tiff_lzw", dpi=(300, 300))
            rgb.save(SUB_DIR / f"{stem}.pdf", format="PDF", resolution=300.0)
    print("Exported 300-DPI RGB LZW TIFF & PDF figures (Figure_1..4 + Graphical_Abstract) into submission_package/")

    ms_md = (MS_DIR / "cisprotect_kir_manuscript.md").read_text(encoding="utf-8")
    sections = parse_manuscript_sections(ms_md)

    # 1. Editorial Manager Word Manuscript (.docx) + LibreOffice preview PDF
    kir_docx = SUB_DIR / "CisProtect_KIR_Manuscript.docx"
    build_kir_manuscript_docx(sections, kir_docx)
    subprocess.run(
        [SOFFICE_BIN, "--headless", "--convert-to", "pdf", "--outdir", str(SUB_DIR), str(kir_docx)],
        check=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    # Rename preview cleanly
    lo_pdf = SUB_DIR / "CisProtect_KIR_Manuscript.pdf"
    prev_pdf = SUB_DIR / "CisProtect_KIR_Manuscript_Preview.pdf"
    if lo_pdf.exists():
        lo_pdf.replace(prev_pdf)
    print(f"Rendered LibreOffice DOCX preview PDF: {prev_pdf}")

    # 2. Cover Letter (.docx + .pdf)
    build_cover_letter(
        MS_DIR / "cover_letter_kir.md",
        SUB_DIR / "CisProtect_KIR_Cover_Letter.docx",
        SUB_DIR / "CisProtect_KIR_Cover_Letter.pdf",
    )

    # 3. STROBE + TRIPOD-AI Reporting Checklist (.docx + .pdf)
    build_checklist(
        MS_DIR / "strobe_tripod_checklist.md",
        SUB_DIR / "CisProtect_STROBE_TRIPOD_AI_Checklist.docx",
        SUB_DIR / "CisProtect_STROBE_TRIPOD_AI_Checklist.pdf",
    )

    # 4. bioRxiv Submission-Ready Preprint PDF (Chrome headless)
    build_biorxiv_pdf(sections, SUB_DIR / "CisProtect_bioRxiv_Preprint.pdf")

    print("\nALL SUBMISSION ASSETS READY IN:", SUB_DIR)
    for p in sorted(SUB_DIR.iterdir()):
        print(f"  {p.name:48s}  {p.stat().st_size / 1e6:6.2f} MB")


if __name__ == "__main__":
    main()
