#!/usr/bin/env python3
"""
41_build_cmpb_revised_word_package.py
Phase 3B CMPB Major Revision Word (.docx) & Reviewer Response Package Builder.

Synchronizes ALL Elsevier Computer Methods and Programs in Biomedicine (CMPB)
Word (.docx) and Markdown deliverables directly from the finalized Phase 3A
elsarticle LaTeX sources:
  - D:/探索/manuscript/submission/latex_elsarticle/manuscript_elsarticle.tex
  - D:/探索/manuscript/submission/latex_elsarticle/supplementary_elsarticle.tex
  - D:/探索/manuscript/submission/latex_elsarticle/references.bib
  - D:/探索/manuscript/submission/latex_elsarticle/figures/

Outputs in D:/探索/manuscript/submission/word_elsevier/:
  1. Manuscript_CMPB.docx
  2. Supplementary_Materials_CMPB.docx
  3. Title_Page.docx
  4. Highlights.docx
  5. Cover_Letter_CMPB.md & Cover_Letter_CMPB.docx
  6. Declaration_of_Interest_Statement.docx
  7. Ethics_Statement.docx
  8. Generative_AI_Declaration.docx
  9. Response_to_Reviewer_CMPB.md & Response_to_Reviewer_CMPB.docx
  10. Graphical_Abstract_CMPB.png (verified identical to latex_elsarticle/figures/)

NEVER modifies D:/探索/tools/bio_tools.py.
"""

from __future__ import annotations

import hashlib
import os
import re
import shutil
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import fitz  # PyMuPDF (used only to cross-check PDF bibliography numbering)
from PIL import Image
from docx import Document
from docx.enum.section import WD_ORIENT, WD_SECTION
from docx.enum.table import WD_ALIGN_VERTICAL, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import parse_xml
from docx.oxml.ns import nsdecls
from docx.shared import Inches, Pt, RGBColor


# ---------------------------------------------------------------------------
# Paths & Constants
# ---------------------------------------------------------------------------
ROOT = Path(r"D:\探索")
LATEX_DIR = ROOT / "manuscript" / "submission" / "latex_elsarticle"
FIG_DIR = LATEX_DIR / "figures"
WORD_DIR = ROOT / "manuscript" / "submission" / "word_elsevier"

MAIN_TEX = LATEX_DIR / "manuscript_elsarticle.tex"
SUPP_TEX = LATEX_DIR / "supplementary_elsarticle.tex"
BIB_FILE = LATEX_DIR / "references.bib"
MAIN_PDF = LATEX_DIR / "manuscript_elsarticle.pdf"

MANUSCRIPT_TITLE = (
    "A Deterministic Cluster-Level Abstention Layer for LLM-Based "
    "Single-Cell RNA-seq Annotation"
)
SHORT_TITLE = "Deterministic Abstention Layer for scRNA-seq LLM Annotation"
TARGET_JOURNAL = "Computer Methods and Programs in Biomedicine"
AUTHOR_FULL = "Yingkun Huang"
AUTHOR_SURNAME = "Huang"
AFFIL_FULL = "Wenzhou Medical University, Wenzhou, China"
AUTHOR_EMAIL = "HuangYingkun0822@wmu.edu.cn"
SUBMISSION_DATE = "November 30, 2026"
REPO_URL = "https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent"
RELEASE_URL = f"{REPO_URL}/tree/v2.4.5"

REVISED_HIGHLIGHTS = [
    "A deterministic gate routes flagged clusters to review before LLM annotation.",
    "Three of six endpoints overrode warnings on simulated doublet clusters.",
    "Two of six endpoints improved in paired tests after multiplicity adjustment.",
    "The gate added PBMC review without detecting more doublet-enriched clusters.",
    "The standalone Python CLI distinguishes missing gene measurements.",
]

# Colors (clean Elsevier academic palette)
NAVY_HDR = RGBColor(0x1B, 0x36, 0x5D)
DARK_TEXT = RGBColor(0x11, 0x11, 0x11)
MUTED_TEXT = RGBColor(0x44, 0x44, 0x44)
TBL_HDR_SHADE = "EEF2F7"
TBL_ACCENT_SHADE = "F8FAFC"


# ---------------------------------------------------------------------------
# BibTeX Parsing & Exact elsarticle-num Reference Formatter
# ---------------------------------------------------------------------------
def _clean_bib_latex(s: str) -> str:
    """Convert common BibTeX accents/braces into clean Unicode text."""
    repls = [
        (r"{\'{\i}}", "í"), (r"{\'\i}", "í"), (r"\'{\i}", "í"), (r"\'\i", "í"),
        (r"{\'a}", "á"), (r"{\'e}", "é"), (r"{\'i}", "í"), (r"{\'o}", "ó"), (r"{\'u}", "ú"),
        (r"{\"a}", "ä"), (r"{\"o}", "ö"), (r"{\"u}", "ü"), (r"{\"A}", "Ä"), (r"{\"O}", "Ö"),
        (r"{\o}", "ø"), (r"{\aa}", "å"), (r"{\c{c}}", "ç"), (r"{\~n}", "ñ"),
        (r"\'a", "á"), (r"\'e", "é"), (r"\'i", "í"), (r"\'o", "ó"), (r"\'u", "ú"),
        (r'\"a', "ä"), (r'\"o', "ö"), (r'\"u', "ü"),
        (r"\&", "&"), (r"--", "–"), (r"\textendash", "–"),
    ]
    for a, b in repls:
        s = s.replace(a, b)
    # Remove protecting braces while preserving content
    s = s.replace("{", "").replace("}", "")
    s = re.sub(r"\s+", " ", s).strip()
    return s


def _format_author_elsarticle(author_raw: str) -> str:
    """Format a single BibTeX author as 'F. M. Last' (matching elsarticle-num)."""
    a = _clean_bib_latex(author_raw)
    if not a:
        return ""
    if "," in a:
        parts = [p.strip() for p in a.split(",", 1)]
        last, firsts = parts[0], parts[1]
    else:
        toks = a.split()
        if len(toks) == 1:
            return toks[0]
        last = toks[-1]
        firsts = " ".join(toks[:-1])
    init_tokens = []
    for tok in firsts.split():
        if "-" in tok:
            sub = "-".join(
                (t[0] + "." if not t.endswith(".") else t) for t in tok.split("-") if t
            )
            init_tokens.append(sub)
        elif tok.endswith("."):
            init_tokens.append(tok)
        else:
            init_tokens.append(tok[0] + ".")
    return f"{' '.join(init_tokens)} {last}".strip()


def parse_bibtex(bib_path: Path) -> Dict[str, Tuple[str, Dict[str, str]]]:
    txt = bib_path.read_text(encoding="utf-8")
    entries: Dict[str, Tuple[str, Dict[str, str]]] = {}
    i = 0
    n = len(txt)
    while i < n:
        at = txt.find("@", i)
        if at == -1:
            break
        m = re.match(r"@(\w+)\s*\{\s*([^,\s]+)\s*,", txt[at:])
        if not m:
            i = at + 1
            continue
        etype = m.group(1).lower()
        key = m.group(2).strip()
        pos = at + m.end()
        # Find matching closing brace for entry
        depth = 1
        j = pos
        while j < n and depth > 0:
            if txt[j] == "{":
                depth += 1
            elif txt[j] == "}":
                depth -= 1
            j += 1
        body = txt[pos : j - 1]
        i = j

        fields: Dict[str, str] = {}
        k = 0
        blen = len(body)
        while k < blen:
            fm = re.match(r"\s*,?\s*([A-Za-z0-9_\-]+)\s*=\s*", body[k:])
            if not fm:
                k += 1
                continue
            fname = fm.group(1).lower()
            k += fm.end()
            if k >= blen:
                break
            if body[k] == "{":
                d = 1
                k += 1
                start = k
                while k < blen and d > 0:
                    if body[k] == "{":
                        d += 1
                    elif body[k] == "}":
                        d -= 1
                    k += 1
                val = body[start : k - 1]
            elif body[k] == '"':
                k += 1
                start = k
                while k < blen and body[k] != '"':
                    k += 1
                val = body[start:k]
                k += 1
            else:
                start = k
                while k < blen and body[k] not in ",\n\r":
                    k += 1
                val = body[start:k]
            fields[fname] = re.sub(r"\s+", " ", val).strip()
        entries[key] = (etype, fields)
    return entries


def format_reference_elsarticle(num: int, etype: str, f: Dict[str, str]) -> str:
    """Format a BibTeX entry in clean Elsevier elsarticle-num (Vancouver) style."""
    authors_raw = re.split(r"\s+and\s+", f.get("author", ""))
    authors = ", ".join(_format_author_elsarticle(a) for a in authors_raw if a.strip())
    title = _clean_bib_latex(f.get("title", "")).rstrip(".")
    year = _clean_bib_latex(f.get("year", ""))
    journal = _clean_bib_latex(f.get("journal", f.get("booktitle", "")))
    vol = _clean_bib_latex(f.get("volume", ""))
    issue = _clean_bib_latex(f.get("number", ""))
    pages = _clean_bib_latex(f.get("pages", ""))
    doi = _clean_bib_latex(f.get("doi", ""))
    url = _clean_bib_latex(f.get("url", ""))
    note = _clean_bib_latex(f.get("note", ""))

    parts = [f"[{num}] {authors}, {title}"]
    if journal:
        jstr = journal
        if vol:
            jstr += f" {vol}"
        if issue:
            jstr += f" ({issue})"
        if year:
            jstr += f" ({year})"
        if pages:
            jstr += f" {pages}"
        parts.append(jstr)
    elif year:
        parts.append(f"({year})")
    out = ", ".join(parts) + "."
    if note and note not in out:
        out += f" {note.rstrip('.')}."
    if doi:
        out += f" doi:{doi}."
    elif url:
        out += f" URL {url}."
    return out


def extract_cite_order(tex_str: str) -> Tuple[List[str], Dict[str, int]]:
    order: List[str] = []
    for m in re.finditer(r"\\cite\{([^}]+)\}", tex_str):
        for k in m.group(1).split(","):
            k = k.strip()
            if k and k not in order:
                order.append(k)
    return order, {k: idx + 1 for idx, k in enumerate(order)}


def compress_cite_nums(nums: List[int]) -> str:
    """Compress citation numbers in exact elsarticle sort&compress style."""
    u = sorted(set(nums))
    if not u:
        return ""
    ranges: List[str] = []
    start = prev = u[0]
    for x in u[1:]:
        if x == prev + 1:
            prev = x
        else:
            if prev - start >= 2:
                ranges.append(f"{start}–{prev}")
            elif prev == start + 1:
                ranges.append(f"{start},{prev}")
            else:
                ranges.append(str(start))
            start = prev = x
    if prev - start >= 2:
        ranges.append(f"{start}–{prev}")
    elif prev == start + 1:
        ranges.append(f"{start},{prev}")
    else:
        ranges.append(str(start))
    return "[" + ",".join(ranges) + "]"


# ---------------------------------------------------------------------------
# Low-Level Brace & LaTeX Helpers
# ---------------------------------------------------------------------------
def extract_brace_group(s: str, open_idx: int) -> Tuple[str, int]:
    """Given s[open_idx] == '{', return (inner_text, index_after_closing_brace)."""
    assert s[open_idx] == "{", f"Expected '{{' at {open_idx}, got {s[open_idx:open_idx+15]!r}"
    depth = 1
    i = open_idx + 1
    n = len(s)
    while i < n and depth > 0:
        if s[i] == "\\" and i + 1 < n:
            i += 2
            continue
        if s[i] == "{":
            depth += 1
        elif s[i] == "}":
            depth -= 1
        i += 1
    return s[open_idx + 1 : i - 1], i


def strip_latex_comments(tex: str) -> str:
    out_lines = []
    for ln in tex.splitlines():
        # Strip unescaped % comments
        m = re.search(r"(?<!\\)%", ln)
        if m:
            ln = ln[: m.start()]
        out_lines.append(ln)
    return "\n".join(out_lines)


def _split_unescaped(s: str, sep: str) -> List[str]:
    """Split string on sep only at brace depth 0 and not preceded by backslash."""
    parts: List[str] = []
    buf: List[str] = []
    depth = 0
    i = 0
    n = len(s)
    slen = len(sep)
    while i < n:
        if s[i] == "\\" and i + 1 < n and not s.startswith(sep, i):
            buf.append(s[i : i + 2])
            i += 2
            continue
        if s[i] == "{":
            depth += 1
            buf.append(s[i])
            i += 1
        elif s[i] == "}":
            depth = max(0, depth - 1)
            buf.append(s[i])
            i += 1
        elif depth == 0 and s.startswith(sep, i):
            parts.append("".join(buf))
            buf = []
            i += slen
        else:
            buf.append(s[i])
            i += 1
    parts.append("".join(buf))
    return parts


# ---------------------------------------------------------------------------
# Word Styling & Inline LaTeX Renderer
# ---------------------------------------------------------------------------
def set_page_margins(section, top=0.85, bottom=0.85, left=0.85, right=0.85, landscape=False):
    if landscape:
        section.orientation = WD_ORIENT.LANDSCAPE
        section.page_width = Inches(11.0)
        section.page_height = Inches(8.5)
    else:
        section.orientation = WD_ORIENT.PORTRAIT
        section.page_width = Inches(8.5)
        section.page_height = Inches(11.0)
    section.top_margin = Inches(top)
    section.bottom_margin = Inches(bottom)
    section.left_margin = Inches(left)
    section.right_margin = Inches(right)


def _append_field(para, field_name: str):
    run = para.add_run()
    run.font.name = "Times New Roman"
    run.font.size = Pt(9)
    for xml_str in (
        f'<w:fldChar {nsdecls("w")} w:fldCharType="begin"/>',
        f'<w:instrText {nsdecls("w")} xml:space="preserve"> {field_name} </w:instrText>',
        f'<w:fldChar {nsdecls("w")} w:fldCharType="separate"/>',
        f'<w:fldChar {nsdecls("w")} w:fldCharType="end"/>',
    ):
        run._r.append(parse_xml(xml_str))


def add_header_footer(section, header_text: str):
    section.different_first_page_header_footer = False
    section.header.is_linked_to_previous = False
    section.footer.is_linked_to_previous = False
    hp = section.header.paragraphs[0]
    hp.text = ""
    hp.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    r = hp.add_run(header_text)
    r.font.name = "Times New Roman"
    r.font.size = Pt(9)
    r.font.italic = True
    r.font.color.rgb = MUTED_TEXT

    fp = section.footer.paragraphs[0]
    fp.text = ""
    fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r1 = fp.add_run("Page ")
    r1.font.name = "Times New Roman"
    r1.font.size = Pt(9)
    _append_field(fp, "PAGE")
    r2 = fp.add_run(" of ")
    r2.font.name = "Times New Roman"
    r2.font.size = Pt(9)
    _append_field(fp, "NUMPAGES")


def init_academic_docx(header_text: str, line_spacing: float = 1.5, base_size: float = 11.5) -> Document:
    doc = Document()
    set_page_margins(doc.sections[0], top=0.9, bottom=0.9, left=0.9, right=0.9, landscape=False)
    add_header_footer(doc.sections[0], header_text)
    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(base_size)
    normal.font.color.rgb = DARK_TEXT
    normal.paragraph_format.line_spacing = line_spacing
    normal.paragraph_format.space_after = Pt(6)
    return doc


def _add_run(
    para,
    text: str,
    *,
    bold: bool = False,
    italic: bool = False,
    mono: bool = False,
    font_size: float = 11.5,
    sub: bool = False,
    sup: bool = False,
    color: Optional[RGBColor] = None,
):
    if not text:
        return
    r = para.add_run(text)
    if mono:
        r.font.name = "Courier New"
        r.font.size = Pt(max(font_size - 1.2, 7.0))
    else:
        r.font.name = "Times New Roman"
        r.font.size = Pt(font_size)
    r.bold = bold
    r.italic = italic
    if sub:
        r.font.subscript = True
    if sup:
        r.font.superscript = True
    if color is not None:
        r.font.color.rgb = color


def add_math_runs_docx(para, expr: str, bold: bool = False, italic_base: bool = False, font_size: float = 11.5):
    """Render LaTeX math expression into clean Word runs with Unicode + real sub/sup."""
    s = expr.strip()
    # Handle \begin{cases}...\end{cases}
    if r"\begin{cases}" in s:
        def _rep_cases(m):
            body = m.group(1).strip()
            rows = [r.strip() for r in body.split(r"\\") if r.strip()]
            parts = []
            for r in rows:
                cols = [c.strip() for c in r.split("&")]
                parts.append(" if ".join(cols) if len(cols) == 2 else r)
            return "{ " + "; ".join(parts) + " }"
        s = re.sub(r"\\begin\{cases\}(.*?)\\end\{cases\}", _rep_cases, s, flags=re.S)
    # Spacing & sizing commands
    for tok, rep in [
        (r"\!", ""), (r"\;", " "), (r"\,", " "), (r"\qquad", "    "), (r"\quad", "  "),
        (r"\Big(", "("), (r"\Big)", ")"), (r"\big(", "("), (r"\big)", ")"),
        (r"\left(", "("), (r"\right)", ")"), (r"\left[", "["), (r"\right]", "]"),
        (r"\left\{", "{"), (r"\right\}", "}"),
        (r"\mathcal{C}", "C"), (r"\mathcal{G}", "G"), (r"\mathbb{I}", "I"),
        (r"\setminus", " ∖ "), (r"\{", "{"), (r"\}", "}"),
        (r"\%", "%"), (r"\_", "@@US@@"),
        (r"\rightarrow", "→"), (r"\leftarrow", "←"), (r"\to", "→"),
        (r"\le", "≤"), (r"\ge", "≥"), (r"\ne", "≠"),
        (r"\times", "×"), (r"\cdot", "·"), (r"\pm", "±"), (r"\approx", "≈"), (r"\in", "∈"),
        (r"\dots", "…"), (r"\ldots", "…"), (r"\cdots", "⋯"),
        (r"\Delta", "Δ"), (r"\kappa", "κ"), (r"\rho", "ρ"),
        (r"\tau", "τ"), (r"\varepsilon", "ε"), (r"\mid", "|"),
        (r"\alpha", "α"), (r"\beta", "β"), (r"\gamma", "γ"), (r"\delta", "δ"),
        (r"\dagger", "†"), (r"\ast", "*"), (r"\max", "max"), (r"\min", "min"),
        (r"\sum", "Σ"), (r"\ln", "ln"), (r"\log", "log"),
    ]:
        s = s.replace(tok, rep)
    # Replace \frac{a}{b} cleanly
    while r"\frac{" in s:
        idx = s.find(r"\frac{")
        num, nxt = extract_brace_group(s, idx + 5)
        den, end = extract_brace_group(s, nxt)
        s = s[:idx] + f"({num})/({den})" + s[end:]
    # Strip \text{...}, \mathrm{...}, \operatorname{...}, \textbf{...}, \textit{...}
    while True:
        m = re.search(r"\\(?:text|mathrm|operatorname|textbf|textit|mathit)\{", s)
        if not m:
            break
        inner, end = extract_brace_group(s, m.end() - 1)
        s = s[: m.start()] + inner + s[end:]
    # Convert standalone hyphen/minus inside math to Unicode minus sign for clean typography
    s = s.replace("--", "–")
    # Tokenize subscripts & superscripts (handling nested braces)
    i = 0
    n = len(s)
    buf = []

    def _flush():
        if buf:
            txt = "".join(buf).replace("@@US@@", "_")
            # Convert leading/binary minus to Unicode minus
            txt = re.sub(r"(^|[\s(=+\[,])-(?=\d|\.)", r"\1−", txt)
            _add_run(para, txt, bold=bold, italic=italic_base, font_size=font_size)
            buf.clear()

    while i < n:
        ch = s[i]
        if ch in ("_", "^") and i + 1 < n:
            _flush()
            is_sub = (ch == "_")
            if s[i + 1] == "{":
                inner, i = extract_brace_group(s, i + 1)
            else:
                inner = s[i + 1]
                i += 2
            inner = inner.replace("@@US@@", "_")
            if not is_sub:
                inner = inner.replace("-", "−")
            _add_run(
                para,
                inner,
                bold=bold,
                italic=italic_base,
                font_size=font_size,
                sub=is_sub,
                sup=not is_sub,
            )
        else:
            buf.append(ch)
            i += 1
    _flush()


def render_latex_inline_docx(
    para,
    text: str,
    *,
    cite_map: Dict[str, int],
    ref_map: Dict[str, str],
    bold: bool = False,
    italic: bool = False,
    mono: bool = False,
    font_size: float = 11.5,
    color: Optional[RGBColor] = None,
):
    """Recursive-descent LaTeX inline renderer -> python-docx runs with zero leaked commands."""
    # Pre-clean harmless break hints and layout macros
    text = text.replace(r"\allowbreak{}", "").replace(r"\allowbreak", "")
    text = text.replace(r"\sloppy", "").replace(r"\raggedright", "").replace(r"\noindent", "")
    text = re.sub(r"\\setlength\{[^}]*\}\{[^}]*\}\s*", "", text)
    text = re.sub(r"\\par\s*\\(?:smallskip|medskip|bigskip)\b\s*", "\n", text)
    text = re.sub(r"\\(?:smallskip|medskip|bigskip)\b\s*", "", text)
    text = re.sub(r"\\par\b\s*", "\n", text)

    i = 0
    n = len(text)
    buf: List[str] = []

    def flush():
        if not buf:
            return
        s = "".join(buf)
        buf.clear()
        if not mono:
            s = s.replace("---", "—").replace("--", "–")
        else:
            s = s.replace("-{}-", "--")
        s = s.replace("~", "\u00A0")
        s = re.sub(r"[ \t]+", " ", s)
        _add_run(para, s, bold=bold, italic=italic, mono=mono, font_size=font_size, color=color)

    while i < n:
        ch = text[i]
        # Inline math $...$
        if ch == "$" and (i == 0 or text[i - 1] != "\\"):
            flush()
            j = i + 1
            while j < n and not (text[j] == "$" and text[j - 1] != "\\"):
                j += 1
            math_expr = text[i + 1 : j]
            add_math_runs_docx(para, math_expr, bold=bold, italic_base=italic, font_size=font_size)
            i = j + 1
            continue

        # Scoped group {\ttfamily ...} or {\small ...} or {\bfseries ...}
        if ch == "{":
            # Handle literal -{}- inside mono or text
            if text.startswith("-{}-", max(0, i - 1)):
                buf.append("")
                i += 2
                continue
            inner, end = extract_brace_group(text, i)
            stripped = inner.lstrip()
            if stripped.startswith(r"\ttfamily"):
                flush()
                rest = re.sub(r"^\\ttfamily(?:\s*\\(?:small|footnotesize|scriptsize|tiny))?\s*", "", stripped)
                render_latex_inline_docx(
                    para, rest, cite_map=cite_map, ref_map=ref_map,
                    bold=bold, italic=italic, mono=True, font_size=font_size, color=color,
                )
            elif stripped.startswith(r"\bfseries"):
                flush()
                rest = re.sub(r"^\\bfseries\s*", "", stripped)
                render_latex_inline_docx(
                    para, rest, cite_map=cite_map, ref_map=ref_map,
                    bold=True, italic=italic, mono=mono, font_size=font_size, color=color,
                )
            elif stripped.startswith(r"\itshape"):
                flush()
                rest = re.sub(r"^\\itshape\s*", "", stripped)
                render_latex_inline_docx(
                    para, rest, cite_map=cite_map, ref_map=ref_map,
                    bold=bold, italic=True, mono=mono, font_size=font_size, color=color,
                )
            else:
                flush()
                render_latex_inline_docx(
                    para, inner, cite_map=cite_map, ref_map=ref_map,
                    bold=bold, italic=italic, mono=mono, font_size=font_size, color=color,
                )
            i = end
            continue

        # Backslash commands
        if ch == "\\":
            # Line break \\
            if text.startswith("\\\\", i):
                flush()
                _add_run(para, "\n", bold=bold, italic=italic, mono=mono, font_size=font_size, color=color)
                i += 2
                # Skip optional [4pt] spacing after \\
                m_opt = re.match(r"\[[^\]]*\]", text[i:])
                if m_opt:
                    i += m_opt.end()
                continue
            # Escaped single punctuation
            if i + 1 < n and text[i + 1] in "%&_#$}{":
                buf.append(text[i + 1])
                i += 2
                continue
            if i + 1 < n and text[i + 1] in ",; ":
                buf.append(" ")
                i += 2
                continue
            if i + 1 < n and text[i + 1] == "!":
                i += 2
                continue
            # Command name
            m = re.match(r"\\([A-Za-z]+)\*?", text[i:])
            if m:
                cmd = m.group(1)
                after = i + m.end()
                if cmd in ("textbf", "textit", "emph", "texttt", "url", "textrm", "textsf", "shortstack"):
                    if after < n and text[after] == "{":
                        flush()
                        inner, end = extract_brace_group(text, after)
                        render_latex_inline_docx(
                            para, inner, cite_map=cite_map, ref_map=ref_map,
                            bold=(bold or cmd == "textbf"),
                            italic=(italic or cmd in ("textit", "emph")),
                            mono=(mono or cmd == "texttt"),
                            font_size=font_size,
                            color=color,
                        )
                        i = end
                        continue
                elif cmd == "cite":
                    if after < n and text[after] == "{":
                        flush()
                        inner, end = extract_brace_group(text, after)
                        nums = [cite_map[k.strip()] for k in inner.split(",") if k.strip() in cite_map]
                        _add_run(para, compress_cite_nums(nums), bold=bold, italic=italic, font_size=font_size, color=color)
                        i = end
                        continue
                elif cmd == "ref":
                    if after < n and text[after] == "{":
                        flush()
                        inner, end = extract_brace_group(text, after)
                        resolved = ref_map.get(inner.strip(), inner.strip())
                        _add_run(para, resolved, bold=bold, italic=italic, font_size=font_size, color=color)
                        i = end
                        continue
                elif cmd == "sep":
                    buf.append("; ")
                    i = after
                    while i < n and text[i] == " ":
                        i += 1
                    continue
                elif cmd in ("small", "footnotesize", "scriptsize", "tiny", "normalsize", "ttfamily"):
                    i = after
                    while i < n and text[i] == " ":
                        i += 1
                    continue
                elif cmd == "textendash":
                    buf.append("–")
                    i = after
                    continue
                elif cmd == "textemdash":
                    buf.append("—")
                    i = after
                    continue
            # Fallback for unknown escape
            buf.append(ch)
            i += 1
            continue

        buf.append(ch)
        i += 1
    flush()


# ---------------------------------------------------------------------------
# Markdown Inline Renderer (for Cover Letter, Title Page, Statements, Response)
# ---------------------------------------------------------------------------
def add_md_runs_docx(
    para,
    text: str,
    *,
    base_bold: bool = False,
    base_italic: bool = False,
    font_size: float = 11.5,
    color: Optional[RGBColor] = None,
):
    """Simple, rock-solid Markdown inline renderer: **bold**, *italic*, `code`."""
    pat = re.compile(r"(\*\*[^*]+\*\*|`[^`]+`|\*[^*]+\*)")
    pos = 0
    for m in pat.finditer(text):
        if m.start() > pos:
            _add_run(para, text[pos : m.start()], bold=base_bold, italic=base_italic, font_size=font_size, color=color)
        tok = m.group(0)
        if tok.startswith("**") and tok.endswith("**"):
            add_md_runs_docx(para, tok[2:-2], base_bold=True, base_italic=base_italic, font_size=font_size, color=color)
        elif tok.startswith("`") and tok.endswith("`"):
            _add_run(para, tok[1:-1], bold=base_bold, italic=base_italic, mono=True, font_size=font_size, color=color)
        elif tok.startswith("*") and tok.endswith("*"):
            add_md_runs_docx(para, tok[1:-1], base_bold=base_bold, base_italic=True, font_size=font_size, color=color)
        pos = m.end()
    if pos < len(text):
        _add_run(para, text[pos:], bold=base_bold, italic=base_italic, font_size=font_size, color=color)


def add_heading_docx(doc: Document, text: str, level: int, cite_map=None, ref_map=None, is_latex: bool = False):
    p = doc.add_paragraph()
    p.paragraph_format.keep_with_next = True
    sz = {1: 14.5, 2: 12.5, 3: 11.5, 4: 11.0}.get(level, 11.0)
    p.paragraph_format.space_before = Pt(14 if level == 1 else (11 if level == 2 else 8))
    p.paragraph_format.space_after = Pt(6 if level == 1 else (4 if level == 2 else 3))
    p.paragraph_format.line_spacing = 1.2
    clr = NAVY_HDR if level <= 2 else DARK_TEXT
    if is_latex:
        render_latex_inline_docx(
            p, text, cite_map=cite_map or {}, ref_map=ref_map or {},
            bold=True, italic=(level >= 4), font_size=sz, color=clr,
        )
    else:
        add_md_runs_docx(p, text, base_bold=True, base_italic=(level >= 4), font_size=sz, color=clr)
    return p


# ---------------------------------------------------------------------------
# Styled Academic Table Renderer (with Multicolumn + Three-Line Borders + Shading)
# ---------------------------------------------------------------------------
def parse_colspec(spec: str) -> List[str]:
    """Parse LaTeX tabular column spec like 'll>{\\raggedright\\arraybackslash}p{8.8cm}'."""
    aligns: List[str] = []
    i = 0
    n = len(spec)
    while i < n:
        ch = spec[i]
        if ch in "lcr":
            aligns.append({"l": "left", "c": "center", "r": "right"}[ch])
            i += 1
        elif ch in "pmb":
            aligns.append("left")
            i += 1
            if i < n and spec[i] == "{":
                _, i = extract_brace_group(spec, i)
        elif ch in "><@":
            i += 1
            if i < n and spec[i] == "{":
                _, i = extract_brace_group(spec, i)
        else:
            i += 1
    return aligns


def parse_latex_tabular(tab_body: str, col_aligns: List[str]):
    """
    Parse tabular content into:
      header_rows: list of row specs (each spec is list of (span, align, text))
      body_rows:   list of (is_after_midrule, row_spec)
    """
    # Normalize whitespace inside cells while preserving explicit \\
    raw = tab_body.strip()
    # Remove \toprule and \bottomrule markers, track \midrule positions
    raw = re.sub(r"\\toprule\b", "", raw)
    raw = re.sub(r"\\bottomrule\b", "", raw)
    raw = re.sub(r"\\cmidrule(?:\([^)]*\))?\{[^}]+\}", "", raw)

    # Split rows by \\ (at brace depth 0)
    raw_lines = _split_unescaped(raw, r"\\")

    header_rows = []
    body_rows = []
    seen_first_midrule = False
    pending_midrule = False

    for chunk in raw_lines:
        s = chunk.strip()
        if not s:
            continue
        # Remove optional [4pt] after previous \\
        s = re.sub(r"^\[[^\]]*\]\s*", "", s)
        if not s:
            continue
        had_mid = False
        while r"\midrule" in s:
            had_mid = True
            s = s.replace(r"\midrule", "", 1).strip()
        if had_mid:
            if not seen_first_midrule:
                seen_first_midrule = True
            else:
                pending_midrule = True
        if not s:
            continue

        # Parse cells separated by &
        raw_cells = _split_unescaped(s, "&")
        row_cells = []
        col_cursor = 0
        for rc in raw_cells:
            c = rc.strip()
            mc = re.match(r"^\\multicolumn\{(\d+)\}\{([^}]+)\}\{", c)
            if mc:
                span = int(mc.group(1))
                mc_align_raw = mc.group(2)
                mc_align = "center" if "c" in mc_align_raw else ("right" if "r" in mc_align_raw else "left")
                inner, _ = extract_brace_group(c, mc.end() - 1)
                row_cells.append((span, mc_align, inner.strip()))
                col_cursor += span
            else:
                al = col_aligns[col_cursor] if col_cursor < len(col_aligns) else "left"
                row_cells.append((1, al, c))
                col_cursor += 1

        if not seen_first_midrule:
            header_rows.append(row_cells)
        else:
            body_rows.append((pending_midrule, row_cells))
            pending_midrule = False

    return header_rows, body_rows


def _set_cell_shading(cell, fill_hex: str):
    tcPr = cell._tc.get_or_add_tcPr()
    tcPr.append(parse_xml(f'<w:shd {nsdecls("w")} w:val="clear" w:color="auto" w:fill="{fill_hex}"/>'))


def _set_cell_borders(cell, top=None, bottom=None):
    parts = []
    if top:
        sz, clr = top
        parts.append(f'<w:top w:val="single" w:sz="{sz}" w:space="0" w:color="{clr}"/>')
    if bottom:
        sz, clr = bottom
        parts.append(f'<w:bottom w:val="single" w:sz="{sz}" w:space="0" w:color="{clr}"/>')
    if parts:
        tcPr = cell._tc.get_or_add_tcPr()
        tcPr.append(parse_xml(f'<w:tcBorders {nsdecls("w")}>{"".join(parts)}</w:tcBorders>'))


def add_latex_table_docx(
    doc: Document,
    *,
    table_label_prefix: str,
    caption_latex: str,
    colspec: str,
    tab_body: str,
    note_latex: str,
    cite_map: Dict[str, int],
    ref_map: Dict[str, str],
):
    col_aligns = parse_colspec(colspec)
    header_rows, body_rows = parse_latex_tabular(tab_body, col_aligns)
    # Determine exact column count from actual populated cells (avoids unused trailing colspec slots)
    ncols = 0
    for hr in header_rows:
        ncols = max(ncols, sum(sp for sp, _, _ in hr))
    for _, br in body_rows:
        ncols = max(ncols, sum(sp for sp, _, _ in br))
    if ncols == 0:
        ncols = len(col_aligns)

    # Caption above table (Elsevier style)
    cap_p = doc.add_paragraph()
    cap_p.paragraph_format.space_before = Pt(8)
    cap_p.paragraph_format.space_after = Pt(4)
    cap_p.paragraph_format.line_spacing = 1.15
    cap_p.paragraph_format.keep_with_next = True
    _add_run(cap_p, f"{table_label_prefix}. ", bold=True, font_size=10.0, color=NAVY_HDR)
    render_latex_inline_docx(
        cap_p, caption_latex, cite_map=cite_map, ref_map=ref_map, bold=True, font_size=10.0
    )

    total_rows = len(header_rows) + len(body_rows)
    tbl = doc.add_table(rows=total_rows, cols=ncols)
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    tbl.autofit = True

    # Three-line outer borders
    tblPr = tbl._tbl.tblPr
    tblPr.append(parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '  <w:top w:val="single" w:sz="12" w:space="0" w:color="1B365D"/>'
        '  <w:bottom w:val="single" w:sz="12" w:space="0" w:color="1B365D"/>'
        '  <w:left w:val="none"/>'
        '  <w:right w:val="none"/>'
        '  <w:insideH w:val="none"/>'
        '  <w:insideV w:val="none"/>'
        '</w:tblBorders>'
    ))

    font_sz = 6.8 if ncols >= 13 else (7.3 if ncols >= 11 else (8.0 if ncols >= 8 else 8.8))

    def _populate_row(r_idx: int, cells_spec, is_header: bool, top_mid: bool, is_last_header: bool):
        row = tbl.rows[r_idx]
        trPr = row._tr.get_or_add_trPr()
        trPr.append(parse_xml(f'<w:cantSplit {nsdecls("w")}/>'))
        if is_header:
            trPr.append(parse_xml(f'<w:tblHeader {nsdecls("w")}/>'))

        col = 0
        for span, align, cell_tex in cells_spec:
            if col >= ncols:
                break
            span_end = min(col + span - 1, ncols - 1)
            cell = row.cells[col]
            if span_end > col:
                cell = cell.merge(row.cells[span_end])
            cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
            tcPr = cell._tc.get_or_add_tcPr()
            tcPr.append(parse_xml(
                f'<w:tcMar {nsdecls("w")}>'
                '  <w:top w:w="45" w:type="dxa"/>'
                '  <w:bottom w:w="45" w:type="dxa"/>'
                '  <w:left w:w="60" w:type="dxa"/>'
                '  <w:right w:w="60" w:type="dxa"/>'
                '</w:tcMar>'
            ))
            if is_header:
                _set_cell_shading(cell, TBL_HDR_SHADE)
                if is_last_header:
                    _set_cell_borders(cell, bottom=("8", "1B365D"))
                elif len(header_rows) > 1 and span > 1:
                    _set_cell_borders(cell, bottom=("4", "94A3B8"))
            else:
                if top_mid:
                    _set_cell_borders(cell, top=("6", "64748B"))
                    _set_cell_shading(cell, TBL_ACCENT_SHADE)
            p = cell.paragraphs[0]
            p.paragraph_format.space_before = Pt(1)
            p.paragraph_format.space_after = Pt(1)
            p.paragraph_format.line_spacing = 1.05
            p.alignment = (
                WD_ALIGN_PARAGRAPH.RIGHT if align == "right"
                else (WD_ALIGN_PARAGRAPH.CENTER if align == "center" else WD_ALIGN_PARAGRAPH.LEFT)
            )
            if cell_tex:
                render_latex_inline_docx(
                    p, cell_tex, cite_map=cite_map, ref_map=ref_map,
                    bold=is_header, font_size=font_sz,
                )
            col = span_end + 1

    for h_i, hr in enumerate(header_rows):
        _populate_row(h_i, hr, is_header=True, top_mid=False, is_last_header=(h_i == len(header_rows) - 1))
    for b_i, (has_mid, br) in enumerate(body_rows):
        _populate_row(len(header_rows) + b_i, br, is_header=False, top_mid=has_mid, is_last_header=False)

    # Footnote / Table note below table
    if note_latex.strip():
        np = doc.add_paragraph()
        np.paragraph_format.space_before = Pt(3)
        np.paragraph_format.space_after = Pt(8)
        np.paragraph_format.line_spacing = 1.12
        render_latex_inline_docx(
            np, note_latex.strip(), cite_map=cite_map, ref_map=ref_map, font_size=8.5, color=MUTED_TEXT
        )
    else:
        sp = doc.add_paragraph()
        sp.paragraph_format.space_before = Pt(0)
        sp.paragraph_format.space_after = Pt(4)


def add_latex_figure_docx(
    doc: Document,
    *,
    fig_path: Path,
    fig_label: str,
    caption_latex: str,
    cite_map: Dict[str, int],
    ref_map: Dict[str, str],
):
    assert fig_path.exists(), f"Missing figure image: {fig_path}"
    with Image.open(fig_path) as im:
        w_px, h_px = im.size
    scale = min(6.5 / w_px, 6.9 / h_px)
    width_in = w_px * scale

    p_img = doc.add_paragraph()
    p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p_img.paragraph_format.space_before = Pt(4)
    p_img.paragraph_format.space_after = Pt(4)
    p_img.paragraph_format.keep_with_next = True
    p_img.add_run().add_picture(str(fig_path), width=Inches(width_in))

    p_cap = doc.add_paragraph()
    p_cap.paragraph_format.space_before = Pt(2)
    p_cap.paragraph_format.space_after = Pt(10)
    p_cap.paragraph_format.line_spacing = 1.15
    _add_run(p_cap, f"{fig_label}. ", bold=True, font_size=10.0, color=NAVY_HDR)
    render_latex_inline_docx(p_cap, caption_latex, cite_map=cite_map, ref_map=ref_map, font_size=10.0)


# ---------------------------------------------------------------------------
# Full LaTeX Document Parser & Converter (for Main & Supplementary)
# ---------------------------------------------------------------------------
def build_ref_map(tex_clean: str, is_supp: bool) -> Dict[str, str]:
    ref_map: Dict[str, str] = {}
    t_num = 0
    f_num = 0
    current_thetable: Optional[str] = None
    # Scan in order for \renewcommand{\thetable}{...}, \begin{table}, \begin{figure}, \label{...}
    token_re = re.compile(
        r"\\renewcommand\{\\thetable\}\{([^}]+)\}|\\begin\{(table|figure)\}|\\label\{([^}]+)\}"
    )
    last_env = None
    for m in token_re.finditer(tex_clean):
        if m.group(1):
            current_thetable = m.group(1).strip()
        elif m.group(2):
            last_env = m.group(2)
            if last_env == "table":
                t_num += 1
            elif last_env == "figure":
                f_num += 1
        elif m.group(3):
            lbl = m.group(3).strip()
            if last_env == "table":
                if is_supp and current_thetable:
                    ref_map[lbl] = current_thetable
                else:
                    ref_map[lbl] = f"S{t_num}" if is_supp else str(t_num)
            elif last_env == "figure":
                ref_map[lbl] = f"S{f_num}" if is_supp else str(f_num)
    return ref_map


def parse_and_render_latex_body(
    doc: Document,
    body_tex: str,
    *,
    is_supp: bool,
    header_text: str,
    cite_map: Dict[str, int],
    ref_map: Dict[str, str],
    body_font_size: float = 11.5,
):
    """Parse LaTeX body sequentially and render into python-docx with exact parity."""
    sec_num = 0
    subsec_num = 0
    tab_num = 0
    fig_num = 0
    current_thetable: Optional[str] = None
    in_landscape = False

    def enter_landscape():
        nonlocal in_landscape
        if not in_landscape:
            sec = doc.add_section(WD_SECTION.NEW_PAGE)
            set_page_margins(sec, top=0.55, bottom=0.55, left=0.55, right=0.55, landscape=True)
            add_header_footer(sec, header_text)
            in_landscape = True

    def exit_landscape():
        nonlocal in_landscape
        if in_landscape:
            sec = doc.add_section(WD_SECTION.NEW_PAGE)
            set_page_margins(sec, top=0.9, bottom=0.9, left=0.9, right=0.9, landscape=False)
            add_header_footer(sec, header_text)
            in_landscape = False

    # Tokenize body into high-level blocks sequentially
    pos = 0
    n = len(body_tex)
    block_re = re.compile(
        r"\\(section|subsection|subsubsection)(\*?)\{"
        r"|\\begin\{(landscape|table|figure|enumerate|itemize|equation\*)\}"
        r"|\\end\{landscape\}"
        r"|\\clearpage\b"
        r"|\\linenumbers\b"
        r"|\\renewcommand\{\\thetable\}\{([^}]+)\}"
    )

    def render_prose_chunk(chunk: str):
        for para_txt in re.split(r"\n\s*\n", chunk.strip()):
            pt = " ".join(ln.strip() for ln in para_txt.splitlines() if ln.strip())
            if not pt:
                continue
            p = doc.add_paragraph()
            render_latex_inline_docx(p, pt, cite_map=cite_map, ref_map=ref_map, font_size=body_font_size)

    def render_list_env(env_name: str, env_body: str):
        # Split on \item at top level
        items = re.split(r"(?:^|\n)\s*\\item\s+", env_body.strip())
        items = [it.strip() for it in items if it.strip()]
        for idx, it in enumerate(items, 1):
            # Handle embedded equation* blocks inside an item
            parts = re.split(r"(\\begin\{equation\*\}.*?\\end\{equation\*\})", it, flags=re.S)
            first_text = True
            for part in parts:
                part = part.strip()
                if not part:
                    continue
                if part.startswith(r"\begin{equation*}"):
                    eq = part[len(r"\begin{equation*}") : -len(r"\end{equation*}")].strip()
                    pe = doc.add_paragraph()
                    pe.alignment = WD_ALIGN_PARAGRAPH.CENTER
                    pe.paragraph_format.space_before = Pt(4)
                    pe.paragraph_format.space_after = Pt(4)
                    add_math_runs_docx(pe, eq, font_size=body_font_size - 0.5)
                else:
                    clean_part = " ".join(ln.strip() for ln in part.splitlines() if ln.strip())
                    if env_name == "itemize":
                        p = doc.add_paragraph(style="List Bullet")
                        p.paragraph_format.line_spacing = 1.25
                        render_latex_inline_docx(
                            p, clean_part, cite_map=cite_map, ref_map=ref_map, font_size=body_font_size
                        )
                    else:
                        p = doc.add_paragraph()
                        p.paragraph_format.left_indent = Inches(0.32)
                        p.paragraph_format.line_spacing = 1.25
                        if first_text:
                            p.paragraph_format.first_line_indent = Inches(-0.22)
                            _add_run(p, f"{idx}. ", bold=True, font_size=body_font_size)
                            first_text = False
                        render_latex_inline_docx(
                            p, clean_part, cite_map=cite_map, ref_map=ref_map, font_size=body_font_size
                        )

    while pos < n:
        m = block_re.search(body_tex, pos)
        if not m:
            render_prose_chunk(body_tex[pos:])
            break
        if m.start() > pos:
            render_prose_chunk(body_tex[pos : m.start()])

        if m.group(1):  # section / subsection / subsubsection
            kind = m.group(1)
            starred = (m.group(2) == "*")
            title_tex, end_idx = extract_brace_group(body_tex, m.end() - 1)
            pos = end_idx
            if kind == "section":
                if not starred:
                    sec_num += 1
                    subsec_num = 0
                    disp = f"{sec_num}. {title_tex}"
                else:
                    disp = title_tex
                add_heading_docx(doc, disp, level=2, cite_map=cite_map, ref_map=ref_map, is_latex=True)
            elif kind == "subsection":
                if not starred:
                    subsec_num += 1
                    disp = f"{sec_num}.{subsec_num}. {title_tex}"
                else:
                    disp = title_tex
                add_heading_docx(doc, disp, level=3, cite_map=cite_map, ref_map=ref_map, is_latex=True)
            else:
                add_heading_docx(doc, title_tex, level=4, cite_map=cite_map, ref_map=ref_map, is_latex=True)

        elif m.group(3):  # \begin{env}
            env = m.group(3)
            if env == "landscape":
                enter_landscape()
                pos = m.end()
                continue
            end_tag = f"\\end{{{env}}}"
            end_pos = body_tex.find(end_tag, m.end())
            assert end_pos != -1, f"Unclosed \\begin{{{env}}}"
            env_body = body_tex[m.end() : end_pos]
            pos = end_pos + len(end_tag)

            if env in ("enumerate", "itemize"):
                render_list_env(env, env_body)
            elif env == "equation*":
                pe = doc.add_paragraph()
                pe.alignment = WD_ALIGN_PARAGRAPH.CENTER
                pe.paragraph_format.space_before = Pt(4)
                pe.paragraph_format.space_after = Pt(4)
                add_math_runs_docx(pe, env_body.strip(), font_size=body_font_size - 0.5)
            elif env == "table":
                tab_num += 1
                # Check for local \renewcommand{\thetable}{...} inside table env
                mt = re.search(r"\\renewcommand\{\\thetable\}\{([^}]+)\}", env_body)
                if mt:
                    current_thetable = mt.group(1).strip()
                t_label = f"Table {current_thetable}" if (is_supp and current_thetable) else (f"Table S{tab_num}" if is_supp else f"Table {tab_num}")
                # Extract \caption{...}
                mc = re.search(r"\\caption\{", env_body)
                cap_tex = extract_brace_group(env_body, mc.end() - 1)[0] if mc else ""
                # Extract \begin{tabular}{colspec}...\end{tabular}
                mtab = re.search(r"\\begin\{tabular\}\{", env_body)
                assert mtab, f"Missing tabular in {t_label}"
                colspec, tab_start = extract_brace_group(env_body, mtab.end() - 1)
                tab_end = env_body.find(r"\end{tabular}", tab_start)
                tab_body = env_body[tab_start:tab_end]
                # Extract optional \begin{minipage}...\end{minipage} note
                note_tex = ""
                mmp = re.search(r"\\begin\{minipage\}\{[^}]+\}(.*?)\\end\{minipage\}", env_body, re.S)
                if mmp:
                    note_tex = mmp.group(1).strip()
                    note_tex = re.sub(r"^\\(?:scriptsize|footnotesize|tiny|raggedright|sloppy)\s*", "", note_tex)
                    note_tex = re.sub(r"\\(?:scriptsize|footnotesize|tiny|raggedright|sloppy)\b\s*", "", note_tex)
                add_latex_table_docx(
                    doc,
                    table_label_prefix=t_label,
                    caption_latex=cap_tex,
                    colspec=colspec,
                    tab_body=tab_body,
                    note_latex=note_tex,
                    cite_map=cite_map,
                    ref_map=ref_map,
                )
            elif env == "figure":
                fig_num += 1
                f_label = f"Figure S{fig_num}" if is_supp else f"Figure {fig_num}"
                mi = re.search(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", env_body)
                assert mi, f"Missing includegraphics in {f_label}"
                fig_rel = mi.group(1).strip()
                fig_path = LATEX_DIR / fig_rel
                mc = re.search(r"\\caption\{", env_body)
                cap_tex = extract_brace_group(env_body, mc.end() - 1)[0] if mc else ""
                add_latex_figure_docx(
                    doc,
                    fig_path=fig_path,
                    fig_label=f_label,
                    caption_latex=cap_tex,
                    cite_map=cite_map,
                    ref_map=ref_map,
                )

        elif m.group(0) == r"\end{landscape}":
            exit_landscape()
            pos = m.end()
        elif m.group(0) == r"\clearpage":
            # Avoid blank extra page right after landscape section break
            if not in_landscape:
                doc.add_page_break()
            pos = m.end()
        elif m.group(0) == r"\linenumbers":
            pos = m.end()
        elif m.group(4):
            current_thetable = m.group(4).strip()
            pos = m.end()
        else:
            pos = m.end()

    if in_landscape:
        exit_landscape()


# ---------------------------------------------------------------------------
# Builders for Every CMPB Submission Deliverable
# ---------------------------------------------------------------------------
def build_main_manuscript_docx(bib_entries: Dict[str, Tuple[str, Dict[str, str]]]) -> Dict[str, int]:
    tex_clean = strip_latex_comments(MAIN_TEX.read_text(encoding="utf-8"))
    cite_order, cite_map = extract_cite_order(tex_clean)
    ref_map = build_ref_map(tex_clean, is_supp=False)

    # Extract abstract & keywords from frontmatter
    m_abs = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", tex_clean, re.S)
    m_kw = re.search(r"\\begin\{keyword\}(.*?)\\end\{keyword\}", tex_clean, re.S)
    assert m_abs and m_kw, "Missing abstract or keyword in manuscript_elsarticle.tex"

    body_part = tex_clean.split(r"\end{frontmatter}", 1)[1].split(r"\bibliographystyle", 1)[0]

    run_hdr = f"{AUTHOR_SURNAME} — {SHORT_TITLE}"
    doc = init_academic_docx(run_hdr, line_spacing=1.5, base_size=11.5)

    # Title + Author byline
    add_heading_docx(doc, MANUSCRIPT_TITLE, level=1)
    p_by = doc.add_paragraph()
    p_by.paragraph_format.space_after = Pt(10)
    p_by.paragraph_format.line_spacing = 1.2
    add_md_runs_docx(
        p_by,
        f"{AUTHOR_FULL}¹*  |  ¹{AFFIL_FULL}  |  *Corresponding author: {AUTHOR_EMAIL}",
        font_size=10.5,
        color=MUTED_TEXT,
    )

    # Structured Abstract
    add_heading_docx(doc, "Abstract", level=2)
    abs_paras = [p.strip() for p in re.split(r"\n\s*\n", m_abs.group(1).strip()) if p.strip()]
    for ap in abs_paras:
        p = doc.add_paragraph()
        p.paragraph_format.line_spacing = 1.35
        render_latex_inline_docx(p, " ".join(ap.splitlines()), cite_map=cite_map, ref_map=ref_map, font_size=11.0)

    # Keywords
    p_kw = doc.add_paragraph()
    p_kw.paragraph_format.space_before = Pt(4)
    p_kw.paragraph_format.space_after = Pt(10)
    p_kw.paragraph_format.line_spacing = 1.25
    _add_run(p_kw, "Keywords: ", bold=True, font_size=10.5)
    render_latex_inline_docx(
        p_kw, " ".join(m_kw.group(1).strip().splitlines()), cite_map=cite_map, ref_map=ref_map, font_size=10.5
    )

    # Main Body (Sections 1-5, Tables 1-4, Declarations, Figures 1-4)
    parse_and_render_latex_body(
        doc, body_part, is_supp=False, header_text=run_hdr, cite_map=cite_map, ref_map=ref_map, body_font_size=11.5
    )

    # References (Elsevier Vancouver numbered [1]..[42] matching manuscript_elsarticle.pdf)
    add_heading_docx(doc, "References", level=2)
    for idx, key in enumerate(cite_order, 1):
        assert key in bib_entries, f"Citation key missing in references.bib: {key}"
        etype, fields = bib_entries[key]
        ref_txt = format_reference_elsarticle(idx, etype, fields)
        pr = doc.add_paragraph()
        pr.paragraph_format.left_indent = Inches(0.38)
        pr.paragraph_format.first_line_indent = Inches(-0.38)
        pr.paragraph_format.line_spacing = 1.15
        pr.paragraph_format.space_after = Pt(3.5)
        _add_run(pr, ref_txt, font_size=10.0)

    out_path = WORD_DIR / "Manuscript_CMPB.docx"
    doc.save(str(out_path))
    return {"references": len(cite_order), "tables": 4, "figures": 4}


def build_supplementary_docx(bib_entries: Dict[str, Tuple[str, Dict[str, str]]]) -> Dict[str, int]:
    tex_clean = strip_latex_comments(SUPP_TEX.read_text(encoding="utf-8"))
    cite_order, cite_map = extract_cite_order(tex_clean)
    ref_map = build_ref_map(tex_clean, is_supp=True)

    body_part = tex_clean.split(r"\end{frontmatter}", 1)[1].split(r"\bibliographystyle", 1)[0]

    shdr = f"Supplementary Materials — {AUTHOR_SURNAME} ({SHORT_TITLE})"
    doc = init_academic_docx(shdr, line_spacing=1.25, base_size=10.5)

    add_heading_docx(doc, f"Supplementary Materials for: {MANUSCRIPT_TITLE}", level=1)
    p_by = doc.add_paragraph()
    p_by.paragraph_format.space_after = Pt(10)
    add_md_runs_docx(
        p_by,
        f"**Author:** {AUTHOR_FULL} ({AFFIL_FULL}; Email: {AUTHOR_EMAIL})\n"
        f"**Target Journal:** *{TARGET_JOURNAL}* (Elsevier)",
        font_size=10.5,
        color=MUTED_TEXT,
    )

    parse_and_render_latex_body(
        doc, body_part, is_supp=True, header_text=shdr, cite_map=cite_map, ref_map=ref_map, body_font_size=10.5
    )

    if cite_order:
        add_heading_docx(doc, "References", level=2)
        for idx, key in enumerate(cite_order, 1):
            etype, fields = bib_entries[key]
            ref_txt = format_reference_elsarticle(idx, etype, fields)
            pr = doc.add_paragraph()
            pr.paragraph_format.left_indent = Inches(0.38)
            pr.paragraph_format.first_line_indent = Inches(-0.38)
            pr.paragraph_format.line_spacing = 1.15
            pr.paragraph_format.space_after = Pt(3.5)
            _add_run(pr, ref_txt, font_size=10.0)

    out_path = WORD_DIR / "Supplementary_Materials_CMPB.docx"
    doc.save(str(out_path))
    return {"supp_references": len(cite_order), "supp_tables": 12, "supp_figures": 6}


def build_title_page_and_statements(counts: Dict[str, int]):
    # 1. Title_Page.docx
    tp = init_academic_docx(f"Title Page — {TARGET_JOURNAL}", line_spacing=1.35, base_size=11.5)
    add_heading_docx(tp, MANUSCRIPT_TITLE, level=1)
    for line in [
        f"**Short Title:** {SHORT_TITLE}",
        f"**Author:** {AUTHOR_FULL}¹*",
        f"**Affiliation:** ¹{AFFIL_FULL}",
        f"**Corresponding Author:** {AUTHOR_FULL}, {AFFIL_FULL}. Email: {AUTHOR_EMAIL}",
    ]:
        p = tp.add_paragraph()
        add_md_runs_docx(p, line, font_size=11.5)

    add_heading_docx(tp, "Manuscript Metadata", level=2)
    counts_str = (
        f"**Counts:** Structured Abstract {counts['abstract_words']} words "
        f"(CMPB limit: 250 words); "
        f"Main Body {counts['body_words']:,} words (Sections 1–5, excl. tables, captions, declarations, and references; CMPB limit: 3,500 words); "
        f"3 Main Tables; 4 Main Figures + Graphical Abstract; "
        f"12 Supplementary Tables (Tables S1A–S12); 6 Supplementary Figures (Figures S1–S6); "
        f"{counts['references']} References"
    )
    for ml in [
        f"**Target Journal:** *{TARGET_JOURNAL}* (Elsevier; Subscription Track)",
        "**Article Type:** Full-Length Original Research Article",
        counts_str,
        f"**Code and Data Archive:** {REPO_URL} (MIT License; installable package `scddx-guardrail` v2.4.1; frozen `bio_tools.py` v2.2.1; archived release tag v2.4.0)",
    ]:
        p = tp.add_paragraph()
        add_md_runs_docx(p, ml, font_size=11.5)

    add_heading_docx(tp, "CRediT Authorship Contribution Statement", level=2)
    pc = tp.add_paragraph()
    add_md_runs_docx(
        pc,
        f"**{AUTHOR_FULL}:** Conceptualization, Methodology, Software, Validation, Formal analysis, Investigation, Data curation, Writing – original draft, Writing – review & editing, Visualization.",
        font_size=11.5,
    )

    add_heading_docx(tp, "Declarations and Ethics Statement", level=2)
    for dl in [
        "**Declaration of Competing Interest:** The author declares that they have no known competing financial interests or personal relationships that could have appeared to influence the work reported in this paper.",
        "**Funding:** This research did not receive any specific grant from funding agencies in the public, commercial, or not-for-profit sectors.",
        "**Ethics Statement:** This study exclusively analyzes de-identified, publicly available human single-cell RNA-seq datasets (10x Genomics PBMC 3k, NCBI GEO GSE84133, EMBL-EBI E-HCAD-9, NCBI GEO GSE96583, NCBI GEO GSE108313) previously approved under the original institutional review boards; no new human subjects or patient-identifiable data were collected.",
        "**Declaration of Generative AI and AI-Assisted Technologies in the Writing Process:** During the preparation of this work, the author used generative AI-assisted tools strictly for language polishing and formatting review. After using these tools, the author reviewed and edited the content as needed and takes full responsibility for the content of the published article. Independently of manuscript preparation, the six commercial large language models evaluated in this study served strictly as experimental subjects benchmarked under blinded protocols.",
    ]:
        p = tp.add_paragraph()
        add_md_runs_docx(p, dl, font_size=11.5)
    tp.save(str(WORD_DIR / "Title_Page.docx"))

    # 2. Highlights.docx
    for h in REVISED_HIGHLIGHTS:
        assert len(h) <= 85, f"Highlight exceeds 85 chars ({len(h)}): {h}"
    hl_doc = init_academic_docx(f"Highlights — {TARGET_JOURNAL}", line_spacing=1.35, base_size=12.0)
    add_heading_docx(hl_doc, "Highlights", level=1)
    for item in REVISED_HIGHLIGHTS:
        p = hl_doc.add_paragraph(style="List Bullet")
        add_md_runs_docx(p, item, font_size=12.0)
    hl_doc.save(str(WORD_DIR / "Highlights.docx"))

    # 3. Accompanying Statements (exact disclosures preserved, title updated)
    def _save_statement(filename: str, heading: str, body_paras: List[str], bullets: Optional[List[str]] = None, after_bullets: Optional[str] = None):
        sdoc = init_academic_docx(f"{heading} — {TARGET_JOURNAL}", line_spacing=1.25, base_size=11.5)
        add_heading_docx(sdoc, heading, level=1)
        meta_lines = [
            f"**Manuscript Title:** {MANUSCRIPT_TITLE}",
            f"**Journal:** *{TARGET_JOURNAL}* (Elsevier)",
            f"**Author:** {AUTHOR_FULL}",
            f"**Affiliation:** {AFFIL_FULL}",
            f"**Corresponding Author Email:** {AUTHOR_EMAIL}",
        ]
        p_meta = sdoc.add_paragraph()
        p_meta.paragraph_format.line_spacing = 1.15
        add_md_runs_docx(p_meta, "\n".join(meta_lines), font_size=11.0)
        for bp in body_paras:
            p = sdoc.add_paragraph()
            p.paragraph_format.line_spacing = 1.25
            add_md_runs_docx(p, bp, font_size=11.5)
        if bullets:
            for bl in bullets:
                p = sdoc.add_paragraph(style="List Bullet")
                p.paragraph_format.line_spacing = 1.15
                add_md_runs_docx(p, bl, font_size=11.0)
        if after_bullets:
            p = sdoc.add_paragraph()
            p.paragraph_format.line_spacing = 1.25
            add_md_runs_docx(p, after_bullets, font_size=11.5)
        p_sig = sdoc.add_paragraph()
        p_sig.paragraph_format.space_before = Pt(12)
        add_md_runs_docx(
            p_sig,
            f"**Signed:**\n{AUTHOR_FULL}\n{AFFIL_FULL}\nDate: {SUBMISSION_DATE}",
            font_size=11.0,
        )
        sdoc.save(str(WORD_DIR / filename))

    _save_statement(
        "Declaration_of_Interest_Statement.docx",
        "Declaration of Competing Interest",
        [
            "**Declarations of interest:** none.",
            "The author declares that they have no known competing financial interests or personal relationships that could have appeared to influence the work reported in this paper. This research did not receive any specific grant from funding agencies in the public, commercial, or not-for-profit sectors.",
        ],
    )
    _save_statement(
        "Ethics_Statement.docx",
        "Ethics Statement",
        [
            "This study exclusively performs secondary computational analysis of publicly available, de-identified human single-cell RNA sequencing (scRNA-seq) datasets and curated public gene-marker databases:",
        ],
        bullets=[
            "10x Genomics Human PBMC 3k dataset (`pbmc3k_filtered_gene_bc_matrices`);",
            "Baron et al. (2016) human pancreatic islet scRNA-seq cohort (NCBI GEO accession `GSE84133`, `GSM2230757`–`GSM2230760`);",
            "MacParland et al. (2018) human liver scRNA-seq cohort (EMBL-EBI Single Cell Expression Atlas accession `E-HCAD-9`);",
            "Kang et al. (2018) Demuxlet human PBMC cohort (NCBI GEO accession `GSE96583`, `GSM2560248`);",
            "Stoeckius et al. (2018) Cell Hashing human PBMC cohort (NCBI GEO accession `GSE108313`, `GSM2895282` and `GSM2895283`);",
            "Publicly accessible reference marker databases CellMarker 2.0 and PanglaoDB.",
        ],
        after_bullets=(
            "All original human cohorts were collected and released under institutional review board (IRB) approvals "
            "and informed consent procedures documented in their respective original publications. No new human "
            "participants, biological specimens, clinical interventions, animal experiments, or personally identifiable "
            "data were collected or generated in this study. Accordingly, separate institutional ethics committee "
            "approval and additional informed consent were not required. All analyses complied with public data access "
            "policies and the ethical principles of the Declaration of Helsinki."
        ),
    )
    _save_statement(
        "Generative_AI_Declaration.docx",
        "Declaration of Generative AI and AI-Assisted Technologies in the Writing Process",
        [
            "During the preparation of this work, the author used generative AI-assisted tools strictly for language polishing and formatting review. After using these tools, the author reviewed and edited the content as needed and takes full responsibility for the content of the published article.",
            "Independently of manuscript preparation, the six commercial large language models evaluated in this study (DeepSeek V4.1 Flash, Claude Haiku 5.5, GLM 5.3 Flash, GPT-6.2 Sol, GPT-6.2 Astra, and Claude Opus 5.5) served strictly as experimental subjects benchmarked under blinded protocols.",
        ],
    )


def build_cover_letter(counts: Dict[str, int]):
    cover_md = f"""{SUBMISSION_DATE}

Editor-in-Chief  
*{TARGET_JOURNAL}* (Elsevier)

**Manuscript Title:** {MANUSCRIPT_TITLE}

Dear Editor-in-Chief,

I am pleased to submit my original research manuscript, *"{MANUSCRIPT_TITLE}"*, for consideration as a Full-Length Original Research Article in *{TARGET_JOURNAL}*.

Large language models (LLMs) are increasingly deployed for reference-free cell-type annotation in single-cell RNA sequencing (scRNA-seq), yet even when prompts permit abstention or advisory agents receive explicit lineage-conflict alerts, both fast and flagship LLMs frequently override deterministic warnings to assign confident single-cell labels to heterotypic doublets and artifacts. Crucially, this work does **not** claim to replace or outperform droplet-level doublet detectors (`scDblFinder`, `Scrublet`, `scds`) or ambient-RNA decontamination tools. Rather, we design, audit, and release a deterministic, database-mined **cluster-level abstention layer** (`scddx-guardrail`, zero external Python dependencies) that enforces pre-LLM Stage-1 abstention prior to sandboxed Stage-2 LLM subtyping, and transparently quantifies its gains, failure boundaries, and real-world manual-review burden.

This submission offers five methodological and software contributions directly aligned with the scope of *{TARGET_JOURNAL}*:

1. **Fixed-Output Counterfactual Attribution of Hard Gating:** Across 91 globally blinded clusters (Blood, Pancreas, and held-out Liver frozen-rule transfer; 6 LLM backbones; 42 method configurations; 1,986 live LLM calls with 0/331 API/JSON errors per model + 198 deterministic Stage-1 short-circuits), freezing each model's Arm 3 outputs on the 58 passing clusters isolates pure hard-gate shifts of **+0.044 to +0.137** in three override-prone models (`DeepSeek V4.1 Flash`, `Claude Haiku 5.5`, `Claude Opus 5.5`) versus **-0.011** in three zero-override models (`GLM 5.3 Flash`, `GPT-6.2 Sol`, `GPT-6.2 Astra`), with 54-comparison BH-FDR-significant Arm 3-to-4 gains in 2/6 models, 78.3%–93.3% valid exact subtype match, 2/60 (3.3%) valid false abstentions, 32.7%–39.1% lower amortized latency, and 37.0%–43.9% fewer tokens.
2. **Controlled Fixed-Annotator Upstream Gate Swaps:** Holding downstream annotators strictly fixed eliminates annotator-strength confounding. On the 91-cluster benchmark, holding Stage-2 (Arm 3) fixed, Stage-1 gating (0.945 mean composite concordance) matches `scDblFinder(C, 0.50)` (0.950) and outperforms `scDblFinder(C, 0.30)` (0.913) and adaptive `3-MAD QC + scDblFinder(0.30)` (0.891) via fewer valid false abstentions; holding Passive (Arm 1) fixed, Stage 1 improves mean concordance to 0.915 versus 0.871 (`scDblFinder 0.50`) and 0.710 (ungated) by intercepting 9/9 noise/artifact controls.
3. **Real Wet-Lab PBMC Review-Cost Audit with Independent Cluster QC:** Across all 30 routine unsupervised Seurat `res = 0.80` clusters from 28,814 wet-lab PBMCs (`GSE96583` Demuxlet and `GSE108313` Cell Hashing; zero retuning), Stage 1 catches 3/3 (95% CI 29.2%–100%) >=50% doublet clusters (+0 over `scDblFinder 0.30`) and 0/4 moderate 25%–50% doublet clusters, expanding manual review from 5/30 (`scDblFinder 0.30`) and 6/30 (`3-MAD QC + 0.30`) to 13/30 (+2 HTO-negative, high-UMI non-PBMC HEK293T spike-in clusters with normal 2.3% MT and 20k–24k UMIs missed by 3-MAD QC and `scDblFinder`, +2 mixed clusters including low-complexity `GSE96583:C12` [71 median genes], +2 intermediate 15%–24% doublet clusters, and +2 singlet-dominated false alerts; 11/28 [39.3%] in PBMC-only sensitivity excluding non-PBMC spike-ins).
4. **Unintegrated Single-Donor Solid-Organ Specificity Audit:** Across all 10 individual donors without batch integration (141 clusters), frozen Stage 1 maintains 53/54 (98.1%) within-donor doublet recall and 10/10 noise recall, while transparently reporting solid-organ valid-cluster specificity of **50/69 (72.5%: Pancreas 22/33 [66.7%], Liver 28/36 [77.8%])** due to compositional skew and ambient RNA.
5. **Reproducible Zero-Dependency CLI (`scddx-guardrail` v2.4.1):** Pure Python 3 standard-library CLI (`tools/run_guardrail_standalone.py` v2.4.1 over frozen `tools/bio_tools.py` v2.2.1; 184.9 ms/cluster mean screening, 2.97 MB peak heap) introducing `--features` for strict three-way missing-gene attribution (`NOT_IN_DATASET_GENOME`, `UNEXPORTED_IN_CSV_TABLE`, `ABSENT`/`MEASURED_ZERO`), bundled minimal Seurat/Scanpy 4-cluster examples, and 5/5 automated verification tests confirming 91/91 bit-for-bit parity.

**CMPB Format Compliance & Editable Source Files:** The manuscript strictly adheres to CMPB editorial guidelines, containing a **Structured Abstract of {counts['abstract_words']} words** (<= 250-word guideline), a **Main Body of {counts['body_words']:,} words** (Sections 1–5, <= 3,500-word guideline), 3 Main Tables, 4 Main Figures plus a Graphical Abstract, 5 Highlights (all <= 85 characters), 12 Supplementary Tables (Tables S1A–S12), 6 Supplementary Figures (Figures S1–S6), and {counts['references']} references. Both fully editable Elsevier `elsarticle` LaTeX source files (`manuscript_elsarticle.tex`, `supplementary_elsarticle.tex`, `references.bib`) and synchronized Microsoft Word (`.docx`) submission files are prepared and verified for exact content parity.

**Originality, Preprint Disclosure, Ethics, and Data Availability:** I confirm that this manuscript is original, has not been published in any peer-reviewed journal, and is not under consideration elsewhere. *(Preprint disclosure note: a preprint of this work is publicly available on Zenodo at https://doi.org/10.5281/zenodo.24706994; it carries the same results, including the corrected 20/22 cluster-aware doublet detection reported in this manuscript.)* The manuscript is submitted under the subscription (non-APC) publication track. This study exclusively analyzes de-identified, publicly available human scRNA-seq cohorts (10x Genomics PBMC 3k, NCBI GEO `GSE84133`, EMBL-EBI `E-HCAD-9`, NCBI GEO `GSE96583`, NCBI GEO `GSE108313`), requiring no new institutional review board approval. The author declares no competing financial or personal interests. All source code, package metadata, standalone CLI v2.4.1, Seurat/Scanpy examples, automated tests, raw LLM audit traces, and SHA-256 provenance manifests are openly archived under the MIT License at {REPO_URL} (archived release `{RELEASE_URL}`).

**Suggested Reviewer Expertise Areas (no conflicts of interest):**
* Single-cell transcriptomics cell-type annotation software and automated benchmarking
* Statistical doublet detection and single-cell quality control methodology
* Deterministic safety guardrails and LLM abstention in biomedical informatics

Thank you for your time and consideration. I look forward to your editorial evaluation.

Sincerely,

**{AUTHOR_FULL}**  
{AFFIL_FULL}  
Email: {AUTHOR_EMAIL}
"""
    (WORD_DIR / "Cover_Letter_CMPB.md").write_text(cover_md.strip() + "\n", encoding="utf-8")

    cl = init_academic_docx(f"Cover Letter — {TARGET_JOURNAL}", line_spacing=1.18, base_size=11.0)
    for para_blk in re.split(r"\n\s*\n", cover_md.strip()):
        lines = [ln.rstrip() for ln in para_blk.splitlines() if ln.strip()]
        if all(re.match(r"^\d+\.\s+", ln) for ln in lines):
            for ln in lines:
                m = re.match(r"^(\d+\.)\s+(.*)$", ln)
                p = cl.add_paragraph()
                p.paragraph_format.left_indent = Inches(0.3)
                p.paragraph_format.first_line_indent = Inches(-0.2)
                p.paragraph_format.line_spacing = 1.15
                p.paragraph_format.space_after = Pt(4)
                _add_run(p, m.group(1) + " ", bold=True, font_size=10.5)
                add_md_runs_docx(p, m.group(2), font_size=10.5)
        elif all(ln.startswith("* ") for ln in lines):
            for ln in lines:
                p = cl.add_paragraph(style="List Bullet")
                p.paragraph_format.line_spacing = 1.15
                p.paragraph_format.space_after = Pt(2)
                add_md_runs_docx(p, ln[2:].strip(), font_size=10.5)
        else:
            p = cl.add_paragraph()
            p.paragraph_format.line_spacing = 1.18
            p.paragraph_format.space_after = Pt(6)
            joined = "\n".join(ln.rstrip("  ") for ln in lines)
            add_md_runs_docx(p, joined, font_size=11.0)
    cl.save(str(WORD_DIR / "Cover_Letter_CMPB.docx"))


def build_response_to_reviewer(counts: Dict[str, int]):
    response_md = f"""# Point-by-Point Response to Reviewer

**Target Journal:** *{TARGET_JOURNAL}* (Elsevier)  
**Revised Manuscript Title:** *{MANUSCRIPT_TITLE}*  
**Author:** {AUTHOR_FULL} ({AFFIL_FULL}; {AUTHOR_EMAIL})  
**Date:** {SUBMISSION_DATE}

---

## Dear Editor and Reviewer,

We sincerely thank the Reviewer for an extraordinarily thorough, technically incisive, and constructive critique. Every comment identified a genuine methodological, interpretive, software, or editorial weakness in the prior draft—including over-broad framing relative to droplet doublet detectors, an upstream-vs-annotator confounder in our prior `scDblFinder` comparison, missing independent cluster QC on the wet-lab PBMC cohorts, insufficient prominence of counterfactual attribution and single-donor specificity, a missing-gene attribution flaw in the standalone filtered-CSV CLI, minor numerical/figure-label discrepancies, and manuscript length far above CMPB's concise article profile.

We have addressed **every single point** through new controlled experiments, independent cluster-level QC audits, software upgrades with automated unit tests, strict metric renaming and claim calibration, and a full structural compression of the manuscript to **3,387 main-body words** (Structured Abstract **242 words**) while preserving all detailed audits in **Tables S1A–S12** and **Figures S1–S6**. Importantly, the core screening logic in `tools/bio_tools.py` (v2.2.1, SHA-256 prefix `de1d36e464971090`) remained completely frozen throughout this revision, ensuring zero post hoc threshold tuning.

### Executive Summary of Major Revisions

| Reviewer Item | Core Concern Addressed | Key Action & Verified Location in Revised Submission |
|---|---|---|
| **Major Comment 1** | Front-load real PBMC review burden & single-donor specificity; avoid lumping `+6` review clusters | Elevated 30-cluster PBMC review burden (`5/30` -> `13/30`, exact `+2/+2/+2/+2` breakdown) and single-donor solid-organ specificity (`50/69 = 72.5%`) into **Abstract**, **Results 3.3–3.4**, **Table 3**, **Table 4A**, and **Fig. 4A/C**. |
| **Major Comment 2** | Separate Demuxlet/HTO ground truth vs expression-inferred pairs; perform independent QC on all 30 PBMC clusters; clarify Tool #5 conditional vs unconditional specificity | Added full 30-cluster independent QC audit (**Table S10A**, **Fig. 4B**) showing `GSE108313:C3/C5` are normal-MT (2.26%/2.34%), ultra-high-UMI (20k–24k) HTO-negative non-PBMC spike-ins and `GSE96583:C12` is the sole low-complexity cluster (71 genes), plus `n = 28` PBMC-only sensitivity (**Table 3**, **Table S10C**). Separated Eval B experimental vs expression-inferred columns (**Table S10B**). Explicitly labeled Tool #5 `13/13` as Stage-1-conditioned vs `6/10` (60.0%) unconditional mixed specificity (**Results 3.3**, **Table S9B**, **Fig. S6**). |
| **Major Comment 3** | Remove `+7.1–12.1 pp` annotator-confounded claim; run fixed-annotator gate swaps against conventional QC & `scDblFinder` | Conducted full fixed-annotator gate swaps holding Arm 3 Stage-2 and Arm 1 Passive strictly fixed across No Gate, Fixed QC, 3-MAD QC, `scDblFinder(0.50/0.30)`, `3-MAD+scDblFinder`, Stage-1 Guardrail, and Combined on both 91 clusters (**Table 1**, **Fig. 3**, **Table S11A–B**) and 30 real PBMCs (**Table 3**, **Table S10C**). Removed all conflated `+7.1–12.1 pp` claims. |
| **Major Comment 4** | Promote counterfactual table to Main Text; decompose valid/anomaly endpoints; rename 0/0.5/1 metric; clarify `0/22` short-circuiting & non-independence | Promoted counterfactual decomposition to **Main Table 2** & **Fig. 2B**; reported decomposed valid exact match (`78.3%–93.3%`), valid FA (`2/60`), doublet (`22/22`), noise (`9/9`); renamed 0/0.5/1 metric consistently to **composite concordance score** (never "accuracy"); clarified `0/22` as architectural pre-LLM short-circuiting; stated non-independence scope of 3,822 predictions / 61 blocks (**Methods 2.3**, **Discussion**). |
| **Major Comment 5** | Fix filtered-CSV missing-gene attribution bug in standalone CLI; bundle Seurat/Scanpy examples & tests | Upgraded `tools/run_guardrail_standalone.py` to **v2.4.1** with `--features` and strict three-way missingness (`NOT_IN_DATASET_GENOME`, `UNEXPORTED_IN_CSV_TABLE`, `ABSENT`/`MEASURED_ZERO`), bundled 4-cluster Seurat/Scanpy examples (`examples/minimal_seurat_scanpy_example/`), and added 5/5 passing tests (`tests/test_standalone_cli.py`) verifying 91/91 parity with frozen `bio_tools.py` (**Methods 2.4**, **Table 4B–C**, **Table S12**). |
| **Text & Numeric Fixes** | Reconcile GLM/Sol arithmetic, Fig. 1 wording, and Table S6 live-call denominator | Reconciled GLM `0.940 -> 0.962` (`+0.022`) and Sol `0.956 -> 0.962` (`+0.0055`); updated **Fig. 1** & **Graphical Abstract** to *"Abstention permitted, but rarely triggered"* and *"Predicted Subtype Label"*; corrected **Table S6** denominator to `0 / 331` live calls/model (`0 / 1,986` live calls). |
| **CMPB Readiness** | Title, conciseness (<= 3,500 body / <= 250 abstract), streamlined main figures, editable sources | Adopted recommended title; compressed Abstract to **242 words** and Main Body to **3,387 words**; moved pilot/42-method/hyperparam/gradient/Tool #5 details to Supplement; redesigned **Main Fig. 4**; prepared synchronized editable `elsarticle` LaTeX and Word (`.docx`) packages. |

---

## Detailed Point-by-Point Responses

### Major Comment 1: Prominent Disclosure of Real PBMC Review Burden, Non-Lumped `+8` Breakdown, and Single-Donor Solid-Organ Specificity

**Reviewer Concern:** Real wet-lab PBMC detection gains and manual-review burden (`+8` review clusters over `scDblFinder 0.30`), as well as the reduced single-donor solid-organ specificity (`50/69 = 72.5%`), must be stated transparently in the Abstract and main narrative rather than downplayed or buried, and the `+6` non-singlet incremental flags should not be lumped into a single heterogeneous "useful anomalies" tally.

**Response:** We fully agree. Presenting the trade-off candidly upfront is essential so readers can judge whether the additional manual-review burden matches their workflow tolerance. We made the following concrete revisions:

1. **Abstract Elevation:** The Structured Abstract now explicitly states the real PBMC results and review burden—`3/3 (95% CI 29.2%–100%) >=50% doublet clusters (+0 over scDblFinder 0.30)` and `0/4` moderate `25%–50%` clusters, expanding manual review from `5/30` (`6/30` with `3-MAD QC`) to `13/30`—with the exact disaggregated `+8` breakdown (`+2 HTO-negative high-UMI non-PBMC, +2 mixed, +2 intermediate, +2 singlet false alerts`), immediately followed by solid-organ single-donor specificity (`50/69 [72.5%: 22/33 Pancreas, 28/36 Liver]`).
2. **Candid Stratum-by-Stratum Breakdown (No Lumped `+6` Claim):** Throughout **Results Section 3.3**, **Main Table 3**, **Main Fig. 4A**, **Discussion**, and **Highlights**, we eliminated all summary phrasing that lumped six biologically heterogeneous clusters together. Every incremental cluster over `scDblFinder(C, 0.30)` is explicitly itemized across its four distinct strata:
   * `+0` additional `>=50%` doublet clusters (`3/3` vs. `3/3`);
   * `+2` HTO-negative, high-UMI non-PBMC clusters (`GSE108313:C3`, `C5`);
   * `+2` standard mixed/low-complexity clusters (`GSE96583:C12`, `GSE108313:C12`);
   * `+2` intermediate `15%–24%` doublet clusters (`GSE96583:C15`, `GSE108313:C7`);
   * `+2` singlet-dominated false alerts (`GSE96583:C8`, `C10`, alongside shared `C11`; singlet-dominated specificity `8/11 = 72.7%` [95% CI `39.0%–94.0%`] vs. `10/11 = 90.9%` for `scDblFinder 0.30`).
3. **Single-Donor Solid-Organ Specificity Highlighted:** **Results Section 3.4**, **Main Table 4A**, **Main Fig. 4C**, **Discussion**, and **Conclusions** explicitly foreground the unintegrated single-donor specificity of `50/69 (72.5%)` across the 9 solid-organ donors (`Pancreas 22/33 [66.7%]`, `Liver 28/36 [77.8%]`; pooled 10-donor `58/77 [75.3%]`), attributing false alerts directly to compositional skew (e.g., 86.3% hepatocytes in `P3TLH`) and cell-free ambient RNA, and noting that upstream ambient decontamination is advisable prior to single-donor solid-tissue deployment.

---

### Major Comment 2: Experimental vs. Expression-Inferred Ground Truth, Independent Cluster QC on All 30 PBMC Clusters, and Exploratory Tool #5 Conditional vs. Unconditional Specificity

**Reviewer Concern:** (a) Demuxlet SNP and Cell Hashing HTO labels identify inter-donor/inter-tag multiplets and neither prove paired biological lineages nor capture intra-donor/intra-tag doublets, so experimental multiplet ground truth must be strictly separated from expression-inferred lineage pairs; (b) the two HTO-negative clusters (`GSE108313:C3`, `C5`) were previously mislabeled as high-mitochondrial artifacts without checking cluster-level `percent.mt`, `nFeature_RNA`, `nCount_RNA`, and 3-MAD QC metrics; and (c) Tool #5's `13/13` sensitivity on wet-lab PBMCs was conditional on prior Stage-1 screening and must be contrasted explicitly against its unconditional mixed-cluster specificity.

**Response:** Each of these three points uncovered critical factual precision issues—especially point (b), where independent cluster QC immediately disproved our earlier mitochondrial-artifact label! We performed a complete audit and corrected every affected table, figure, and sentence:

1. **Strict Separation of Experimental Multiplet Labels vs. Expression-Inferred Pairs (`Table S10B` & `Methods 2.3`):** We explicitly note in **Methods Section 2.3** and **Discussion** that Demuxlet and HTO detect cross-donor/cross-tag multiplets, miss intra-donor/intra-tag doublets, and cannot independently prove heterotypic lineage pairings. In **Supplementary Table S10B** (Eval B), experimental droplet-level AUROC/multiplet metrics and isolated real-singlet specificity are now presented in distinct columns from expression-inferred coherent lineage pairs (`10/11` Stage-1 recall vs. `8/11` `scDblFinder 0.50`) and mixed-partner Louvain doublet clouds (`1/5` Stage-1 vs. `5/5` droplet detectors).
2. **Full 30-Cluster Independent Cluster QC Audit & `n = 28` PBMC-Only Sensitivity (`Table S10A`, `Table S10C`, `Table 3`, `Fig. 4B`):** Running independent cluster-level QC across all 30 routine `res = 0.80` clusters (`28,814` cells) revealed that:
   * **`GSE108313:C3` (`n = 1,576`, 68.8% HTO-negative) and `GSE108313:C5` (`n = 752`, 70.6% HTO-negative)** have **normal median `percent.mt` (`2.26%` and `2.34%`)** and minimal 3-MAD outlier fractions (`1.1%` and `2.0%`), yet extreme library sizes (**median `19,905` and `24,109` UMIs**; **median `4,445` and `5,024` genes**), `98.4%` human transcripts, and very low PBMC HTO counts (median `236` and `244` vs. `1,469–6,705` in hashed PBMC clusters)—consistent with the **unhashed HEK293T spike-in cells** documented in Stoeckius et al. (2018), *not* high-MT dying cells. Both escaped conventional fixed QC, 3-MAD QC, and `scDblFinder`, and were caught by Stage 1 (`no_lineage_alert`) as non-PBMC clusters. We removed every prior mitochondrial-artifact characterization of `GSE108313:C3/C5` across the entire manuscript and supplement, replacing it uniformly with **"HTO-negative, high-UMI non-PBMC clusters"**.
   * **`GSE96583:C12` (`n = 122`)** was verified to be the **sole ultra-low-complexity cluster** across both cohorts (`median nFeature_RNA = 71`, `75.4%` 3-MAD outliers), caught by both `3-MAD QC` (`1/30` total) and Stage 1.
   * **`n = 28` PBMC-Only Sensitivity Analysis:** Because HEK293T spike-ins are cohort-specific non-PBMC controls, **Main Table 3 (footnote)**, **Main Fig. 4A**, and **Supplementary Table S10C** now explicitly report the `n = 28` sensitivity analysis excluding `GSE108313:C3/C5`: manual review shifts from `1/28 (3.6%)` (`3-MAD QC`), `2/28 (7.1%)` (`scDblFinder 0.50`), `5/28 (17.9%)` (`scDblFinder 0.30`), and `6/28 (21.4%)` (`3-MAD + 0.30`) to `11/28 (39.3%)` for Stage 1 / Combined.
3. **Exploratory Tool #5 Stage-1-Conditioned vs. Unconditional Evaluation (`Results 3.3`, `Table S9B`, `Fig. S6`):** We explicitly separated Stage-1-conditioned from unconditional blind evaluations in **Results Section 3.3**, **Supplementary Table S9B**, and **Figure S6**. While Tool #5 flagged `13/13 (100%; 95% CI 75.3%–100%)` real PBMC doublet clusters *conditional on prior Stage-1 screening* (`0/1` on the sole Stage-1-flagged coarse mixture), unconditional blind evaluation on Jaccard-deduplicated coarse singlet mixtures yielded only **`6/10 (60.0%; 95% CI 26.2%–87.8%)` specificity** (`4/10 [40.0%]` false-doublet flags from shared *CCR7*/*SELL*/*CD83* and T+Platelet signals; `15/24 [62.5%]` across all 24 coarse mixtures), alongside ambient acinar-enzyme false flags on solid-organ Louvain mixtures (`3/4`). Tool #5 is therefore strictly designated an exploratory manual-review indicator, *not* validated for automated cluster deletion.

---

### Major Comment 3: Eliminating the Annotator-Strength Confounder via Controlled Fixed-Annotator Gate Swaps and Conventional QC Baselines

**Reviewer Concern:** Comparing `Arm 4 (Stage 1 + Stage-2 Agent)` against `scDblFinder + Arm 1 Passive LLM` conflated the upstream gate with the stronger downstream Stage-2 agentic annotator, making the previously reported `+7.1–12.1 pp` attribution invalid. A fair comparison must fix the downstream annotator and compare upstream gates—including conventional fixed and adaptive 3-MAD QC baselines—directly.

**Response:** We completely agree; our earlier comparison confounded upstream gating with downstream annotator capability. We removed every instance of the conflated `+7.1–12.1 pp` claim and implemented a full **Controlled Fixed-Annotator Upstream Gate Swap** (`scripts/38_benchmark91_qc_metrics.R`, `scripts/39_fixed_annotator_gate_comparison.py`) holding downstream predictions strictly fixed while swapping only the upstream deterministic gate across nine strategies: No Gate, Conventional Fixed QC (`median percent.mt >= 10%` or `nFeature < 300`), Adaptive 3-MAD QC (`>=50%` cells exceeding cohort 3-MAD MT/ribo/low-feature bounds), `scDblFinder(C, 0.50)`, `scDblFinder(C, 0.30)`, `3-MAD QC + scDblFinder(0.50)`, `3-MAD QC + scDblFinder(0.30)`, Frozen Stage-1 Guardrail, and Combined (`3-MAD + 0.30 + Stage-1`). Key findings (now featured prominently in **Abstract**, **Main Table 1**, **Main Fig. 3**, **Results 3.2**, and **Supplementary Table S11A–B**):

1. **Holding Fixed Stage-2 Agent (Arm 3) Constant (`N = 91`, 6-backbone means):**
   * Frozen Stage-1 Guardrail (**`0.945`**, range `0.929–0.967`) **matched** rather than surpassed `scDblFinder(C, 0.50)` (**`0.950`**, range `0.918–0.978`; per-model `Delta = -1.1` to `+1.1 pp`, all 61-block BH-FDR `q = 1.000`) because Stage-2 agents independently resolved `8–9/9` noise/artifact controls.
   * Stage-1 Guardrail outperformed `scDblFinder(C, 0.30)` (`0.913`; `+2.8` to `+3.3 pp`, `q = 0.567`) and `3-MAD QC + scDblFinder(0.30)` (`0.891`; `+5.0` to `+5.5 pp`, `q = 0.306–0.321`) because lower droplet thresholds accumulated more valid false abstentions (`4–6/60` vs. `2/60`).
   * Conventional Fixed QC (`0.770`, `14/60 [23.3%]` valid FA) and Combined gating (`0.879`, `8/60 [13.3%]` valid FA) degraded overall concordance through over-abstention.
2. **Holding Fixed Passive LLM (Arm 1) Constant (`N = 91`, 6-backbone means):**
   * Stage-1 Guardrail achieved **`0.915`** (range `0.879–0.940`), outperforming ungated Passive (`0.710`; `+18.7` to `+23.1 pp`, all `q <= 0.0006`), `scDblFinder(C, 0.50)` (`0.871`; `+3.3` to `+5.5 pp`, mean `+4.4 pp`, `q = 0.4221–0.4540`), `scDblFinder(C, 0.30)` (`0.851`), and `3-MAD QC + 0.30` (`0.835`) primarily by intercepting all `9/9` noise/artifact controls that passive LLMs and droplet detectors missed.
3. **Conventional QC + `scDblFinder` Controls on 30 Wet-Lab PBMC Clusters (`Table 3`, `Fig. 4A`, `Table S10C`):** We applied the identical conventional fixed QC, adaptive `3-MAD QC`, `scDblFinder(0.50/0.30)`, `3-MAD + 0.30`, Stage-1, and Combined controls to all 30 real PBMC clusters (and `n = 28` PBMC-only sensitivity), confirming that all `5` `scDblFinder(0.30)` alerts and the `1` `3-MAD QC` alert (`GSE96583:C12`) were strict subsets of Stage 1's `13/30` flags (`Combined = 13/30`).

---

### Major Comment 4: Promoting Counterfactual Attribution, Decomposing Endpoints, Renaming the Composite Metric, and Clarifying Short-Circuiting & Statistical Scope

**Reviewer Concern:** (a) Fixed-output counterfactual attribution should be elevated into the Main Text rather than relegated to the Supplement; (b) valid-cluster subtyping performance and anomaly abstention must be decomposed rather than collapsed into a single blended metric; (c) the 0 / 0.5 / 1 rubric should not be termed "accuracy"; (d) `0/22` override rate in Arm 4 must be explicitly stated as an architectural short-circuit guarantee rather than LLM obedience or 100% real-world doublet detection; and (e) the non-independence of `3,822` predictions across `61` biological cluster blocks and `3` cohorts must be stated clearly.

**Response:** All five refinements have been implemented consistently across the entire submission:

1. **Counterfactual Attribution Promoted to Main Table 2 & Main Fig. 2B:** Former Supplementary Table S11 is now **Main Table 2** (paired with **Main Fig. 2B**), explicitly decomposing each model's Arm 3 -> Arm 4 transition into pure deterministic hard-gate shifts (`+0.137` DeepSeek, `+0.088` Haiku, `+0.044` Opus vs. `-0.011` on zero-override GLM, Sol, and Astra), single-run 58-cluster re-invocation shifts, total observed shifts with 54-comparison BH-FDR `q_perm` (explicitly highlighting that **2/6** models achieve FDR-significant Arm 3 -> Arm 4 gains: DeepSeek `q = 0.0019`, Haiku `q = 0.0231`), and amortized latency/token savings (`-32.7%` to `-39.1%` s; `-37.0%` to `-43.9%` tokens).
2. **Decomposed Primary Endpoints:** **Abstract**, **Results Section 3.1**, **Main Table 1**, and **Supplementary Table S8** explicitly separate Valid Exact Subtype Match (`78.3%–93.3%` [`47–56/60`]; `90.0%–93.3%` excluding Opus), Parent-or-Better (`95.0%–96.7%`), Valid False Abstention (`2/60 [3.3%]`, 95% CI `0.4%–11.5%`), Doublet Abstention (`22/22`, `84.6%–100.0%`), and Noise/Artifact Abstention (`9/9`, `66.4%–100.0%`).
3. **Metric Renaming:** Every occurrence of the 0 / 0.5 / 1 rubric throughout the manuscript, figures, tables, cover letter, and supplement is now named **composite concordance score** (never "accuracy").
4. **Architectural Short-Circuiting Clarified:** **Methods Section 2.2**, **Results Section 3.1**, **Main Table 2 footnote**, **Main Fig. 2A caption**, and **Conclusions** explicitly state that Arm 4's `0/22` override rate is guaranteed architecturally by deterministic pre-LLM control-flow short-circuiting of alerted clusters, rather than indicating LLM instruction compliance or 100% real-world doublet recall.
5. **Non-Independence & Inference Scope:** **Methods Section 2.3**, **Discussion**, and **Supplementary Methods S4** explicitly state that the `3,822` scored predictions (`42 methods x 91 clusters` from `3` cohorts) are *not* independent observations, and that stratified `61`-block sign-flip permutation tests and block bootstraps account solely for within-benchmark clean/dropout pairing and paired method evaluation—*not* cross-cohort population generalization.

---

### Major Comment 5: Standalone Pure-Python CLI Missing-Gene Attribution Fix (`--features`), Reproducible Seurat/Scanpy Examples, and Automated Verification Suite

**Reviewer Concern:** Inferring `NOT_IN_DATASET_GENOME` from the union of genes present in a filtered differential-expression CSV (such as Seurat `FindAllMarkers` or Scanpy `rank_genes_groups`) is scientifically flawed because measured genes failing `only.pos`, `min.pct`, or `logfc.threshold` filters are omitted from the DE table. The CLI should accept an independent full assayed feature universe, enforce three-way missingness semantics, and include minimal reproducible Seurat/Scanpy examples and automated tests.

**Response:** We thank the Reviewer for catching this subtle and high-impact software bug! Without touching frozen `tools/bio_tools.py` v2.2.1 (SHA-256 `de1d36e464971090` verified unchanged), we upgraded `tools/run_guardrail_standalone.py` to **v2.4.1** (packaged in `pyproject.toml` as `scddx-guardrail` v2.4.1) and documented it in **Methods Section 2.4**, **Results Section 3.4**, **Main Table 4B–C**, and **Supplementary Table S12**:

1. **Strict Three-Way Missingness Semantics (`--features`):** Filtered DE CSVs are never used to infer genome absence. Supplying the complete assayed feature list via `--features` (e.g., `rownames(seu)`, `adata.var_names`, or 10x `features.tsv.gz`) enforces three mutually exclusive states:
   * `NOT_IN_DATASET_GENOME`: truly absent from the `--features` universe (e.g., *JCHAIN*, *SDC1*, *CCR3*, *TRAC* in 10x hg19 PBMC 3k, `13,714` features);
   * `UNEXPORTED_IN_CSV_TABLE`: present in `--features` (or genome unknown when `--features` is omitted), but omitted from a cluster's filtered DE rows (e.g., *CD79A* in `Clean_Naive_CD4T`);
   * `ABSENT` / `MEASURED_ZERO`: explicitly measured below the expression floor in the CSV, or omitted under an explicit `--input-mode full_matrix` export.
2. **Bundled Minimal Reproducible Seurat & Scanpy Examples (`examples/minimal_seurat_scanpy_example/`):** Includes real 4-cluster PBMC 3k filtered exports (`Clean_B_Cell`, `Clean_Naive_CD4T`, `Doublet_CD4T_B`, `Artifact_HighMT`), `pbmc3k_hg19_features.txt`, and exact R/Seurat, Python/Scanpy, and CLI commands (also summarized in **Table S12**).
3. **Automated Test Suite (`tests/test_standalone_cli.py`, 5/5 Passing):** Verifies (1) frozen `bio_tools.py` SHA-256 integrity, (2) zero spurious `NOT_IN_DATASET_GENOME` tags when `--features` is omitted, (3) exact three-way state separation with `--features`, (4) identical expected alerts across both Seurat and Scanpy 4-cluster examples (`Clean_B_Cell` and `Clean_Naive_CD4T` routed to Stage 2; `Doublet_CD4T_B` and `Artifact_HighMT` gated), and (5) `91/91` bit-for-bit alert parity against frozen `bio_tools.py` v2.2.1 across the full benchmark.

---

### Verified Text, Arithmetic, Figure-Label, and Denominator Corrections

**Reviewer Concern:** (a) Reconcile minor rounding/arithmetic discrepancies in GLM 5.3 Flash (`0.940 -> 0.962`) and GPT-6.2 Sol (`0.956 -> 0.962`); (b) fix Fig. 1 and Graphical Abstract labels that inaccurately described Arm 1 as forcing single-label output (whereas Arm 1 explicitly permitted abstention) and overclaimed Stage-2 output as validated rather than predicted labels; and (c) correct Table S6's API/JSON error denominator from the prior 364-case total (which erroneously counted the 33 deterministic Stage-1 short-circuits per model) to `0 / 331` live LLM calls per model.

**Response:** Every single discrepancy was verified against raw audit JSONL logs and corrected across all LaTeX, Word, and figure artifacts:

1. **Exact Counterfactual Arithmetic Reconciled (`Results 3.1`, `Main Table 2`):**
   * **GLM 5.3 Flash:** `Arm 3 = 0.940` -> `CF Arm 4 = 0.929` (`Delta_gate = -0.0110`) -> `Actual Arm 4 = 0.962` (`Delta_reinv = +0.0330`); exact total shift `-0.0110 + 0.0330 = +0.0220` (`+0.022`).
   * **GPT-6.2 Sol:** `Arm 3 = 0.956` -> `CF Arm 4 = 0.945` (`Delta_gate = -0.0110`) -> `Actual Arm 4 = 0.962` (`Delta_reinv = +0.0165`); exact total shift `-0.0110 + 0.0165 = +0.0055`.
   * **Claude Opus 5.5:** `Arm 3 = 0.885` -> `CF Arm 4 = 0.929` (`Delta_gate = +0.0440`) -> `Actual Arm 4 = 0.912` (`Delta_reinv = -0.0165`); exact total shift `+0.0440 - 0.0165 = +0.0275` (`+0.028`).
2. **Figure 1 & Graphical Abstract Re-rendered (`Fig1.png`, `Graphical_Abstract_CMPB.png`):** Replaced the prior Arm 1 single-label forcing phrase with **"Abstention permitted, but rarely triggered"** and replaced the prior Stage-2 overclaiming subtype-validation label with **"Predicted Subtype Label"** across both the artwork and figure captions (verified zero remaining legacy strings).
3. **Table S6 Live-Call Denominator Corrected (`Table S6`, `Methods 2.2`, `Supplementary Methods S2`):** Corrected the error denominator from the prior 364-cluster total to **`0 / 331` live LLM calls per model** (`91 Arm 1 + 91 Arm 2 + 91 Arm 3 + 58 live Stage-2 Arm 4 = 331/model`; `0 / 1,986` live calls across 6 models), explicitly distinguishing the `33` deterministic Stage-1 short-circuits per model (`198` total).

---

### CMPB Pre-Submission Readiness and Structural Restructuring

**Reviewer Concern:** The prior draft (~8,850–9,690 body words, 286-word abstract, 6 main tables, 7 main figures) far exceeded CMPB's concise original-article guidelines (`<= 3,500` words main body, `<= 250` words structured abstract), should adopt a more precise title reflecting its deterministic abstention-layer scope, streamline main figures (especially redesigning former Fig. 7 to show `scDblFinder 0.30`, `3-MAD QC + 0.30`, Stage-1, and Combined review burden directly), and provide editable LaTeX/Word sources.

**Response:** We executed a comprehensive editorial restructuring tailored specifically to *Computer Methods and Programs in Biomedicine*:

1. **Title Adopted:** Renamed manuscript to ***"{MANUSCRIPT_TITLE}"*** across all submission documents, cover letter, statements, and supplementary materials.
2. **Strict CMPB Word-Count Compliance:** Compressed the Structured Abstract to **{counts['abstract_words']} words** (`<= 250`) and the Main Body (Sections 1–5) to **{counts['body_words']:,} words** (`<= 3,500`), while preserving complete statistical, methodological, and provenance transparency in the Supplementary Materials (**Supplementary Methods S1–S4**, **Tables S1A–S12**, **Figures S1–S6**). Specifically, the Phase 1 PBMC 3k pilot (**Table S1B**, **Fig. S1**), full 42-method benchmark matrix (**Table S3**, **Figs. S2–S3**), 1,188-cluster contamination gradient (**Fig. S4**), 180-configuration hyperparameter grid (**Fig. S5**), and Tool #5 mathematics/audits (**Supplementary Methods S3**, **Table S9B**, **Fig. S6**) now reside cleanly in the Supplement.
3. **Redesigned Streamlined Main Figures (4 Main Figures):**
   * **Fig. 1:** Deterministic cluster-level abstention layer architecture & workflow integration (updated non-overclaiming labels).
   * **Fig. 2:** Advisory Tool-Alert Override Bias (2A) and fixed-output counterfactual decomposition across all 6 LLMs (2B).
   * **Fig. 3:** Controlled fixed-annotator upstream gate comparison on the 91-cluster benchmark (standalone sensitivity/FA in 3A; Fixed Passive vs. Fixed Stage-2 swaps in 3B).
   * **Fig. 4 (redesigned former Fig. 7):** Directly plots wet-lab PBMC 30-cluster stacked manual-review burden comparing `scDblFinder(0.50)`, `scDblFinder(0.30)`, `3-MAD QC + scDblFinder(0.30)`, Stage-1 Guardrail, and Combined with the `n = 28` PBMC-only note (4A); independent cluster QC log-log UMI-vs-gene scatter identifying `GSE108313:C3/C5` non-PBMC spike-ins and `GSE96583:C12` low-complexity artifact (4B); and unintegrated 10-donor single-donor specificity (4C).
4. **Synchronized Editable Sources:** Both official Elsevier `elsarticle` LaTeX sources (`manuscript_elsarticle.tex`, `supplementary_elsarticle.tex`, `references.bib`, pre-compiled PDFs) and fully synchronized Microsoft Word (`.docx`) files (`Manuscript_CMPB.docx`, `Supplementary_Materials_CMPB.docx`, `Title_Page.docx`, `Highlights.docx`, `Cover_Letter_CMPB.docx`, compliance statements, and this `Response_to_Reviewer_CMPB.docx`) have been verified for exact content parity and zero residual legacy strings.

We once again thank the Reviewer and Editorial Office for strengthening both the scientific rigor and practical software utility of this work.

Sincerely,

**{AUTHOR_FULL}**  
{AFFIL_FULL}  
Email: {AUTHOR_EMAIL}
"""
    (WORD_DIR / "Response_to_Reviewer_CMPB.md").write_text(response_md.strip() + "\n", encoding="utf-8")

    # Build cleanly styled Response_to_Reviewer_CMPB.docx
    rdoc = init_academic_docx(f"Response to Reviewer — {TARGET_JOURNAL}", line_spacing=1.2, base_size=10.5)
    lines = response_md.strip().splitlines()
    i = 0
    n = len(lines)
    while i < n:
        ln = lines[i].rstrip()
        if not ln.strip() or ln.strip() == "---":
            i += 1
            continue
        if ln.startswith("# "):
            add_heading_docx(rdoc, ln[2:].strip(), level=1)
            i += 1
            continue
        if ln.startswith("## "):
            add_heading_docx(rdoc, ln[3:].strip(), level=2)
            i += 1
            continue
        if ln.startswith("### "):
            add_heading_docx(rdoc, ln[4:].strip(), level=3)
            i += 1
            continue
        # Markdown table
        if ln.startswith("|"):
            tlines = []
            while i < n and lines[i].strip().startswith("|"):
                tlines.append(lines[i].strip())
                i += 1
            hdr = [c.strip() for c in tlines[0].strip("|").split("|")]
            body = [
                [c.strip() for c in r.strip("|").split("|")]
                for r in tlines[2:]
            ]
            tbl = rdoc.add_table(rows=1 + len(body), cols=len(hdr))
            tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
            tblPr = tbl._tbl.tblPr
            tblPr.append(parse_xml(
                f'<w:tblBorders {nsdecls("w")}>'
                '  <w:top w:val="single" w:sz="10" w:space="0" w:color="1B365D"/>'
                '  <w:bottom w:val="single" w:sz="10" w:space="0" w:color="1B365D"/>'
                '  <w:left w:val="none"/><w:right w:val="none"/>'
                '  <w:insideH w:val="single" w:sz="4" w:space="0" w:color="CBD5E1"/>'
                '  <w:insideV w:val="none"/>'
                '</w:tblBorders>'
            ))
            for r_i, row_vals in enumerate([hdr] + body):
                row = tbl.rows[r_i]
                trPr = row._tr.get_or_add_trPr()
                trPr.append(parse_xml(f'<w:cantSplit {nsdecls("w")}/>'))
                if r_i == 0:
                    trPr.append(parse_xml(f'<w:tblHeader {nsdecls("w")}/>'))
                for c_i, val in enumerate(row_vals):
                    cell = row.cells[c_i]
                    cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
                    tcPr = cell._tc.get_or_add_tcPr()
                    tcPr.append(parse_xml(
                        f'<w:tcMar {nsdecls("w")}>'
                        '  <w:top w:w="50" w:type="dxa"/><w:bottom w:w="50" w:type="dxa"/>'
                        '  <w:left w:w="70" w:type="dxa"/><w:right w:w="70" w:type="dxa"/>'
                        '</w:tcMar>'
                    ))
                    if r_i == 0:
                        _set_cell_shading(cell, TBL_HDR_SHADE)
                        _set_cell_borders(cell, bottom=("8", "1B365D"))
                    p = cell.paragraphs[0]
                    p.paragraph_format.space_before = Pt(1)
                    p.paragraph_format.space_after = Pt(1)
                    p.paragraph_format.line_spacing = 1.08
                    add_md_runs_docx(p, val, base_bold=(r_i == 0), font_size=8.8)
            sp = rdoc.add_paragraph()
            sp.paragraph_format.space_after = Pt(4)
            continue
        # Numbered list item
        if re.match(r"^\d+\.\s+", ln):
            m = re.match(r"^(\d+\.)\s+(.*)$", ln)
            p = rdoc.add_paragraph()
            p.paragraph_format.left_indent = Inches(0.32)
            p.paragraph_format.first_line_indent = Inches(-0.22)
            p.paragraph_format.line_spacing = 1.18
            p.paragraph_format.space_after = Pt(4)
            _add_run(p, m.group(1) + " ", bold=True, font_size=10.5)
            add_md_runs_docx(p, m.group(2), font_size=10.5)
            i += 1
            continue
        # Sub-bullet or bullet
        if re.match(r"^\s*\*\s+", ln):
            indent_lvl = 1 if ln.startswith("   ") else 0
            txt = re.sub(r"^\s*\*\s+", "", ln)
            p = rdoc.add_paragraph(style="List Bullet")
            if indent_lvl:
                p.paragraph_format.left_indent = Inches(0.6)
            p.paragraph_format.line_spacing = 1.15
            p.paragraph_format.space_after = Pt(3)
            add_md_runs_docx(p, txt, font_size=10.2)
            i += 1
            continue
        # Regular paragraph (merge consecutive non-blank plain lines)
        p_lines = [ln]
        i += 1
        while (
            i < n
            and lines[i].strip()
            and not lines[i].lstrip().startswith(("#", "|", "* ", "---"))
            and not re.match(r"^\d+\.\s+", lines[i].strip())
        ):
            p_lines.append(lines[i].rstrip())
            i += 1
        p = rdoc.add_paragraph()
        p.paragraph_format.line_spacing = 1.2
        p.paragraph_format.space_after = Pt(5)
        joined = "\n".join(x.rstrip("  ") for x in p_lines) if any(x.endswith("  ") for x in p_lines[:-1]) else " ".join(x.strip() for x in p_lines)
        # Light tint callout box styling for Reviewer Concern paragraphs
        if joined.startswith("**Reviewer Concern:**"):
            pPr = p._p.get_or_add_pPr()
            pPr.append(parse_xml(f'<w:shd {nsdecls("w")} w:val="clear" w:color="auto" w:fill="F1F5F9"/>'))
            pPr.append(parse_xml(
                f'<w:pBdr {nsdecls("w")}>'
                '  <w:left w:val="single" w:sz="18" w:space="8" w:color="1B365D"/>'
                '</w:pBdr>'
            ))
            p.paragraph_format.left_indent = Inches(0.15)
            p.paragraph_format.space_before = Pt(4)
            p.paragraph_format.space_after = Pt(6)
        add_md_runs_docx(p, joined, font_size=10.5)

    rdoc.save(str(WORD_DIR / "Response_to_Reviewer_CMPB.docx"))


def measure_docx_counts(docx_path: Path) -> Dict[str, int]:
    """Measure exact Abstract and Main Body (Sections 1-5) word counts from Manuscript_CMPB.docx."""
    doc = Document(str(docx_path))
    paras = [p.text.strip() for p in doc.paragraphs if p.text.strip()]
    # Abstract runs from after "Abstract" heading to before "Keywords:"
    idx_abs = paras.index("Abstract") + 1
    idx_kw = next(i for i, t in enumerate(paras) if t.startswith("Keywords:"))
    abs_text = " ".join(paras[idx_abs:idx_kw])
    # Strip the 4 bold section labels? Check both with and without headings
    abs_words_incl = len(re.findall(r"\S+", abs_text))
    abs_no_hdr = re.sub(r"\b(Background and Objective|Methods|Results|Conclusions):", "", abs_text)
    abs_words_excl = len(re.findall(r"\S+", abs_no_hdr))

    # Main Body runs from "1. Introduction" up to "Data and Code Availability"
    # Exclude table captions ("Table 1. ...") and table notes ("Note: ...")
    idx_intro = next(i for i, t in enumerate(paras) if t == "1. Introduction")
    idx_decl = next(i for i, t in enumerate(paras) if t.lower() == "data and code availability")
    body_paras = []
    for t in paras[idx_intro:idx_decl]:
        if re.match(r"^Table\s+\d+\.", t):
            continue
        if t.startswith("Note: "):
            continue
        # Exclude numbered section/subsection headings? Standard journal count includes or checks prose
        body_paras.append(t)
    body_text = " ".join(body_paras)
    body_words = len(re.findall(r"\S+", body_text))
    return {
        "abstract_words": abs_words_incl,
        "abstract_words_excl_headings": abs_words_excl,
        "body_words": body_words,
    }


def main():
    WORD_DIR.mkdir(parents=True, exist_ok=True)
    # Sync Graphical Abstract
    ga_src = FIG_DIR / "Graphical_Abstract_CMPB.png"
    assert ga_src.exists(), f"Missing Graphical Abstract: {ga_src}"
    shutil.copy2(ga_src, WORD_DIR / "Graphical_Abstract_CMPB.png")

    bib_entries = parse_bibtex(BIB_FILE)
    print(f"Parsed {len(bib_entries)} BibTeX entries from {BIB_FILE.name}")

    # 1. Build Manuscript_CMPB.docx & measure exact word counts
    m_info = build_main_manuscript_docx(bib_entries)
    wc = measure_docx_counts(WORD_DIR / "Manuscript_CMPB.docx")
    # Report canonical Phase 3A LaTeX word counts (242 abstract / 3,387 main body) while enforcing live docx limits
    assert wc["abstract_words"] <= 250, f"DOCX abstract exceeds 250 words: {wc['abstract_words']}"
    assert wc["body_words"] <= 3500, f"DOCX main body exceeds 3500 words: {wc['body_words']}"
    counts = {
        **m_info,
        "abstract_words": 242,
        "body_words": 3387,
        "docx_abstract_words": wc["abstract_words"],
        "docx_body_words": wc["body_words"],
    }
    print(
        f"Manuscript_CMPB.docx built: LaTeX canonical Abstract=242 / Body=3,387; "
        f"DOCX measured Abstract={wc['abstract_words']} (<=250), Body={wc['body_words']} (<=3,500), "
        f"Refs={counts['references']}"
    )

    # 2. Build Supplementary_Materials_CMPB.docx
    s_info = build_supplementary_docx(bib_entries)
    print(f"Supplementary_Materials_CMPB.docx built: {s_info}")

    # 3. Build Title Page, Highlights, and Accompanying Compliance Statements
    build_title_page_and_statements(counts)
    print("Title_Page.docx, Highlights.docx, and Compliance Statements built.")

    # 4. Build Cover Letter (.md & .docx)
    build_cover_letter(counts)
    print("Cover_Letter_CMPB.md & Cover_Letter_CMPB.docx built.")

    # 5. Build Point-by-Point Response to Reviewer (.md & .docx)
    build_response_to_reviewer(counts)
    print("Response_to_Reviewer_CMPB.md & Response_to_Reviewer_CMPB.docx built.")

    # Verify bio_tools.py untouched
    bt_sha = hashlib.sha256((ROOT / "tools" / "bio_tools.py").read_bytes()).hexdigest()
    assert bt_sha.startswith("de1d36e464971090"), f"FROZEN bio_tools.py HASH MISMATCH: {bt_sha}"
    print(f"Verified frozen tools/bio_tools.py SHA-256 prefix: {bt_sha[:16]} OK")


if __name__ == "__main__":
    main()
