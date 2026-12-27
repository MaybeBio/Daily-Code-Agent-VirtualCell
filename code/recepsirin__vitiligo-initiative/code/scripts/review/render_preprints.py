#!/usr/bin/env python3
"""Render bioRxiv/medRxiv-ready standalone HTML and vector-embedded PDF preprints.

Converts ``docs/methods-preprint-draft.md``, ``docs/cellgemma-preprint-draft.md``,
``docs/forecasting-preprint-draft.md``, and the segregated CC BY-NC 4.0 companion
``docs/kinome/kinome-preprint-draft.md`` into self-contained HTML (inlined vector SVGs,
canonical public GitHub links, and deterministic offline LaTeX math rendering, zero
external CDN calls) and optional print-ready PDFs via headless Google Chrome into local
gitignored ``exports/preprints/``.

Usage:
    python scripts/review/render_preprints.py
    python scripts/review/render_preprints.py --html-only
    python scripts/review/render_preprints.py --out-dir exports/preprints
"""

from __future__ import annotations

import argparse
import html
import re
import shutil
import subprocess
from pathlib import Path

from markdown_it import MarkdownIt

ROOT = Path(__file__).resolve().parent.parent.parent
DEFAULT_OUT = ROOT / "exports" / "preprints"
REPO_BLOB_BASE = "https://github.com/recepsirin/vitiligo-initiative/blob/master"
DEFAULT_PREPRINTS: tuple[tuple[str, Path], ...] = (
    ("vitiligo-methods-preprint-v2.0", ROOT / "docs" / "methods-preprint-draft.md"),
    ("vitiligo-cellgemma-preprint-v1.0", ROOT / "docs" / "cellgemma-preprint-draft.md"),
    ("vitiligo-forecasting-preprint-v0.3", ROOT / "docs" / "forecasting-preprint-draft.md"),
    ("vitiligo-kinome-technical-note-v1.1", ROOT / "docs" / "kinome" / "kinome-preprint-draft.md"),
)

CHROME_CANDIDATES: tuple[str, ...] = (
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    "google-chrome",
    "chromium",
)

LATEX_SYMBOLS: dict[str, str] = {
    "alpha": "\u03b1",
    "beta": "\u03b2",
    "gamma": "\u03b3",
    "delta": "\u03b4",
    "epsilon": "\u03f5",
    "varepsilon": "\u03b5",
    "kappa": "\u03ba",
    "lambda": "\u03bb",
    "mu": "\u03bc",
    "pi": "\u03c0",
    "rho": "\u03c1",
    "sigma": "\u03c3",
    "tau": "\u03c4",
    "phi": "\u03d5",
    "psi": "\u03c8",
    "omega": "\u03c9",
    "Delta": "\u0394",
    "Phi": "\u03a6",
    "times": "\u00d7",
    "pm": "\u00b1",
    "rightarrow": "\u2192",
    "to": "\u2192",
    "cdot": "\u00b7",
    "le": "\u2264",
    "leq": "\u2264",
    "ge": "\u2265",
    "geq": "\u2265",
    "in": "\u2208",
    "sim": "~",
    "approx": "\u2248",
    "mid": " | ",
    "langle": "\u27e8",
    "rangle": "\u27e9",
    "sum": "\u2211",
    "log": '<span class="m-rm">log</span>',
    "max": '<span class="m-rm">max</span>',
    "min": '<span class="m-rm">min</span>',
    "qquad": "&emsp;&emsp;",
    "quad": "&emsp;",
}

# BMP-universal blackboard glyphs; others (e.g. indicator \mathbb{I}) fall back to bold upright.
BLACKBOARD_MAP: dict[str, str] = {
    "C": "\u2102",
    "R": "\u211d",
    "N": "\u2115",
    "Q": "\u211a",
    "Z": "\u2124",
}

CALLIGRAPHIC_MAP: dict[str, str] = {
    "R": "\u211b",
    "N": "\U0001d4a9",
    "L": "\u2112",
}


def _read_braced(src: str, pos: int) -> tuple[str, int]:
    """Read a balanced ``{...}`` group starting at ``pos``."""
    if pos >= len(src) or src[pos] != "{":
        return "", pos
    depth = 0
    start = pos + 1
    i = pos
    while i < len(src):
        ch = src[i]
        if ch == "\\" and i + 1 < len(src):
            i += 2
            continue
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            if depth == 0:
                return src[start:i], i + 1
        i += 1
    return src[start:], len(src)


def _read_script_arg(src: str, pos: int) -> tuple[str, int]:
    """Read either a braced group or single token after ``_`` / ``^``."""
    while pos < len(src) and src[pos] == " ":
        pos += 1
    if pos >= len(src):
        return "", pos
    if src[pos] == "{":
        return _read_braced(src, pos)
    if src[pos] == "\\":
        m = re.match(r"\\[A-Za-z]+", src[pos:])
        if m:
            return m.group(0), pos + len(m.group(0))
    return src[pos], pos + 1


def _render_plain_text(txt: str) -> str:
    cleaned = txt.replace(r"\_", "_").replace(r"\{", "{").replace(r"\}", "}")
    return html.escape(cleaned)


def render_latex_html(expr: str, *, display: bool = False) -> str:
    """Deterministically convert manuscript LaTeX math into clean semantic HTML."""
    out: list[str] = []
    i = 0
    n = len(expr)
    while i < n:
        ch = expr[i]
        if ch == "\\":
            if i + 1 >= n:
                break
            nxt = expr[i + 1]
            if nxt in "{}%_":
                out.append(html.escape(nxt))
                i += 2
                continue
            if nxt in ",;: ":
                out.append("&thinsp;" if nxt == "," else " ")
                i += 2
                continue
            if nxt == "!":
                i += 2
                continue
            m = re.match(r"\\([A-Za-z]+)", expr[i:])
            if not m:
                i += 1
                continue
            cmd = m.group(1)
            i += len(m.group(0))
            if cmd in ("left", "right", "Big", "big", "bigg", "Bigg"):
                if i < n and expr[i] == ".":
                    i += 1
                continue
            if cmd == "frac":
                num, i = _read_braced(expr, i)
                den, i = _read_braced(expr, i)
                out.append(
                    f'<span class="m-frac">'
                    f'<span class="m-num">{render_latex_html(num)}</span>'
                    f'<span class="m-den">{render_latex_html(den)}</span>'
                    f"</span>"
                )
                continue
            if cmd == "binom":
                top, i = _read_braced(expr, i)
                bot, i = _read_braced(expr, i)
                out.append(
                    f'<span class="m-rm">C</span>({render_latex_html(top)},&thinsp;'
                    f"{render_latex_html(bot)})"
                )
                continue
            if cmd == "sqrt":
                arg, i = _read_braced(expr, i)
                out.append(f'\u221a<span class="m-sqrt">{render_latex_html(arg)}</span>')
                continue
            if cmd in ("text", "mathrm", "operatorname"):
                arg, i = _read_braced(expr, i)
                out.append(f'<span class="m-rm">{_render_plain_text(arg)}</span>')
                continue
            if cmd == "mathbf":
                arg, i = _read_braced(expr, i)
                out.append(f'<strong class="m-bf">{render_latex_html(arg)}</strong>')
                continue
            if cmd == "mathbb":
                arg, i = _read_braced(expr, i)
                pieces = [
                    f'<span class="m-rm">{BLACKBOARD_MAP[c]}</span>'
                    if c in BLACKBOARD_MAP
                    else f'<strong class="m-bf">{html.escape(c)}</strong>'
                    for c in arg
                ]
                out.append("".join(pieces))
                continue
            if cmd == "mathcal":
                arg, i = _read_braced(expr, i)
                mapped = "".join(CALLIGRAPHIC_MAP.get(c, c) for c in arg)
                out.append(f'<span class="m-rm">{html.escape(mapped)}</span>')
                continue
            if cmd == "bar":
                arg, i = _read_braced(expr, i)
                out.append(f'<span class="m-bar">{render_latex_html(arg)}</span>')
                continue
            if cmd == "hat":
                arg, i = _read_braced(expr, i)
                out.append(f'<span class="m-hat">{render_latex_html(arg)}</span>')
                continue
            if cmd in LATEX_SYMBOLS:
                out.append(LATEX_SYMBOLS[cmd])
                continue
            # Fallback: render unknown macro cleanly without crashing
            out.append(f'<span class="m-rm">{html.escape(cmd)}</span>')
            continue

        if ch in ("_", "^"):
            tag = "sub" if ch == "_" else "sup"
            arg, i = _read_script_arg(expr, i + 1)
            out.append(f"<{tag}>{render_latex_html(arg)}</{tag}>")
            continue

        if ch in ("{", "}"):
            i += 1
            continue

        if ch == "-":
            out.append("\u2212")
            i += 1
            continue

        out.append(html.escape(ch))
        i += 1

    body = "".join(out).strip()
    cls = "math-display" if display else "math-inline"
    return f'<div class="{cls}">{body}</div>' if display else f'<span class="{cls}">{body}</span>'


def _preprocess_markdown_math(md_text: str) -> tuple[str, dict[str, str]]:
    """Extract code fences, code spans, escaped dollars, and math into safe tokens."""
    tokens: dict[str, str] = {}

    def _stash(val: str) -> str:
        key = f"ZZTOKEN{len(tokens)}ZZ"
        tokens[key] = val
        return key

    # 1. Protect fenced code blocks
    def _fence(m: re.Match[str]) -> str:
        return _stash(m.group(0))

    text = re.sub(r"```[\s\S]*?```", _fence, md_text)

    # 2. Protect inline code spans
    def _code(m: re.Match[str]) -> str:
        return _stash(m.group(0))

    text = re.sub(r"`[^`\n]+`", _code, text)

    # 3. Replace escaped literal dollars (\$ -> $) via placeholder so math regex ignores them
    text = text.replace(r"\$", _stash("$"))

    # 3b. Protect unescaped currency amounts (e.g. $45/year, $14,658, $166-$340)
    def _currency(m: re.Match[str]) -> str:
        return _stash("$") + m.group(1)

    text = re.sub(
        r"\$(\d[\d,]*(?:\.\d+)?)(?!\d|\.\d|,\d)"
        r"(?=/[A-Za-z]|[\u2013\u2014]\$"
        r"|(?:[,.;:)\]]+(?:\s|$))"
        r"|(?:\s+(?:against|for|to|per|or|and|vs\.?|million|billion|thousand|USD|EUR|GBP)\b))",
        _currency,
        text,
    )

    # 4. Display math $$...$$
    def _disp(m: re.Match[str]) -> str:
        return "\n\n" + _stash(render_latex_html(m.group(1).strip(), display=True)) + "\n\n"

    text = re.sub(r"\$\$([\s\S]*?)\$\$", _disp, text)

    # 5. Inline math $...$ (Pandoc-style boundaries: no leading/trailing space, no trailing digit)
    def _inl(m: re.Match[str]) -> str:
        return _stash(render_latex_html(m.group(1).strip(), display=False))

    text = re.sub(r"(?<!\$)\$(?!\s)([^\$\n]+?)(?<!\s)\$(?!\d)", _inl, text)

    return text, tokens


def _inline_local_svgs(html_body: str, md_path: Path) -> str:
    """Replace ``<p><img src="...svg" alt="..."></p>`` with inline vector SVGs."""
    img_re = re.compile(
        r'<p><img\s+src="([^"]+\.svg)"\s+alt="([^"]*)"\s*/?></p>',
        re.IGNORECASE,
    )

    def _replace(m: re.Match[str]) -> str:
        rel_src = html.unescape(m.group(1))
        svg_path = (md_path.parent / rel_src).resolve()
        if not svg_path.is_file():
            return m.group(0)
        svg_raw = svg_path.read_text(encoding="utf-8").strip()
        # Strip XML declaration if present and make responsive inside print page
        svg_raw = re.sub(r"<\?xml[^>]*\?>\s*", "", svg_raw)
        svg_raw = re.sub(
            r"<svg\b",
            '<svg style="width:100%;height:auto;display:block;"',
            svg_raw,
            count=1,
        )
        return f'<figure class="preprint-figure">{svg_raw}</figure>'

    return img_re.sub(_replace, html_body)


def _rewrite_relative_repo_links(html_body: str, md_path: Path) -> str:
    """Rewrite relative repo file links to canonical public GitHub URLs for PDFs."""
    href_re = re.compile(r'href="([^"]+)"')

    def _replace(m: re.Match[str]) -> str:
        raw_href = html.unescape(m.group(1)).strip()
        if not raw_href or raw_href.startswith(("#", "http://", "https://", "mailto:")):
            return m.group(0)
        path_part, sep, frag = raw_href.partition("#")
        if not path_part:
            return m.group(0)
        resolved = (md_path.parent / path_part).resolve()
        try:
            rel = resolved.relative_to(ROOT.resolve()).as_posix()
        except ValueError:
            return m.group(0)
        url = f"{REPO_BLOB_BASE}/{rel}"
        if sep and frag:
            url = f"{url}#{frag}"
        return f'href="{html.escape(url, quote=True)}"'

    return href_re.sub(_replace, html_body)


PRINT_CSS = """
@page {
  size: letter portrait;
  margin: 0.72in 0.72in 0.78in 0.72in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif;
    font-size: 9pt;
    color: #6b7280;
  }
}
* { box-sizing: border-box; }
body {
  font-family: Georgia, 'Times New Roman', serif;
  font-size: 10.2pt;
  line-height: 1.52;
  color: #111827;
  max-width: 820px;
  margin: 0 auto;
  padding: 28px 24px 48px;
  background: #ffffff;
}
@media print {
  body { max-width: none; padding: 0; font-size: 9.6pt; }
}
h1, h2, h3, h4 {
  font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif;
  color: #0f172a;
  break-after: avoid;
  page-break-after: avoid;
}
h1 { font-size: 19pt; line-height: 1.22; margin: 0 0 10px; border-bottom: 2px solid #0f172a; padding-bottom: 8px; }
h2 { font-size: 13.5pt; margin: 22px 0 8px; border-bottom: 1px solid #e5e7eb; padding-bottom: 4px; }
h3 { font-size: 11.2pt; margin: 16px 0 6px; }
h4 { font-size: 10.2pt; margin: 12px 0 4px; }
p { margin: 0 0 9px; text-align: left; }
ul, ol { margin: 4px 0 10px; padding-left: 22px; }
li { margin-bottom: 4px; }
a { color: #1d4ed8; text-decoration: none; word-break: break-word; }
code {
  font-family: 'SFMono-Regular', Menlo, Consolas, monospace;
  font-size: 8.6pt;
  background: #f1f5f9;
  padding: 1px 4px;
  border-radius: 3px;
}
pre {
  background: #f8fafc;
  border: 1px solid #e2e8f0;
  border-radius: 5px;
  padding: 10px 12px;
  overflow-x: auto;
  font-size: 8.4pt;
  line-height: 1.42;
  break-inside: avoid;
}
pre code { background: transparent; padding: 0; }
hr { border: 0; border-top: 1px solid #d1d5db; margin: 16px 0; }
table {
  width: 100%;
  border-collapse: collapse;
  margin: 12px 0 14px;
  font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif;
  font-size: 8.3pt;
  line-height: 1.35;
  table-layout: auto;
}
th, td {
  border: 1px solid #cbd5e1;
  padding: 5px 7px;
  text-align: left;
  vertical-align: top;
  overflow-wrap: break-word;
  word-break: normal;
}
thead th { background: #f1f5f9; font-weight: 700; color: #0f172a; overflow-wrap: normal; }
td:first-child { min-width: 78px; }
td:first-child code { white-space: nowrap; }
td a, td code { overflow-wrap: anywhere; }
tbody tr:nth-child(even) { background: #f8fafc; }
.preprint-figure {
  margin: 16px 0 8px;
  padding: 10px;
  border: 1px solid #e2e8f0;
  border-radius: 6px;
  background: #ffffff;
  break-inside: avoid;
  page-break-inside: avoid;
  break-after: avoid;
  page-break-after: avoid;
}
.preprint-figure + p {
  font-size: 9pt;
  line-height: 1.44;
  color: #334155;
  margin-bottom: 14px;
  break-before: avoid;
  page-break-before: avoid;
}
ol li { overflow-wrap: break-word; }
.math-display {
  margin: 10px 0 12px;
  padding: 8px 12px;
  background: #f8fafc;
  border-left: 3px solid #2563eb;
  text-align: center;
  font-family: Georgia, 'Cambria Math', serif;
  font-size: 10.2pt;
  overflow-x: auto;
  break-inside: avoid;
}
.math-inline { font-family: Georgia, 'Cambria Math', serif; font-style: italic; }
.m-rm { font-style: normal; font-family: Georgia, serif; }
.m-bf { font-style: normal; font-weight: 700; }
.m-bar { text-decoration: overline; }
.m-hat { position: relative; display: inline-block; }
.m-hat::before { content: "^"; position: absolute; top: -0.58em; left: 0.08em; font-size: 0.78em; font-style: normal; }
.m-frac {
  display: inline-flex;
  flex-direction: column;
  align-items: center;
  vertical-align: middle;
  margin: 0 3px;
  font-size: 0.9em;
  line-height: 1.15;
}
.m-num { border-bottom: 1px solid #111827; padding: 0 3px 1px; }
.m-den { padding: 1px 3px 0; }
.m-sqrt { border-top: 1px solid #111827; padding: 0 2px; }
"""


def render_markdown_to_html(md_path: Path) -> str:
    """Render one markdown manuscript with offline LaTeX math and inlined SVGs."""
    raw = md_path.read_text(encoding="utf-8")
    processed, tokens = _preprocess_markdown_math(raw)

    md = MarkdownIt("gfm-like", {"html": False, "typographer": False, "linkify": False})
    body = md.render(processed)

    # Restore tokens in reverse order so nested/earlier tokens expand cleanly
    for key, val in reversed(list(tokens.items())):
        if val.startswith("```"):
            # Render protected fenced block through markdown-it directly
            val_html = md.render(val)
            body = body.replace(f"<p>{key}</p>", val_html).replace(key, val_html)
        elif val.startswith("`") and val.endswith("`"):
            val_html = f"<code>{html.escape(val[1:-1])}</code>"
            body = body.replace(key, val_html)
        elif val.startswith('<div class="math-display">'):
            body = body.replace(f"<p>{key}</p>", val).replace(key, val)
        else:
            body = body.replace(key, val)

    body = _inline_local_svgs(body, md_path)
    body = _rewrite_relative_repo_links(body, md_path)

    title_match = re.search(r"^#\s+(.+)$", raw, re.MULTILINE)
    title = title_match.group(1).strip() if title_match else md_path.stem

    return (
        "<!doctype html>\n"
        '<html lang="en">\n'
        "<head>\n"
        '  <meta charset="utf-8">\n'
        '  <meta name="viewport" content="width=device-width, initial-scale=1">\n'
        f"  <title>{html.escape(title)}</title>\n"
        f"  <style>{PRINT_CSS}</style>\n"
        "</head>\n"
        f"<body>\n{body}\n</body>\n"
        "</html>\n"
    )


def find_chrome() -> str | None:
    for cand in CHROME_CANDIDATES:
        p = Path(cand)
        if p.is_file():
            return str(p)
        resolved = shutil.which(cand)
        if resolved:
            return resolved
    return None


def print_html_to_pdf(html_path: Path, pdf_path: Path, chrome_bin: str) -> None:
    pdf_path.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [
            chrome_bin,
            "--headless=new",
            "--disable-gpu",
            "--no-sandbox",
            "--no-pdf-header-footer",
            f"--print-to-pdf={pdf_path.resolve()}",
            html_path.resolve().as_uri(),
        ],
        check=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--html-only", action="store_true")
    args = parser.parse_args()

    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    chrome_bin = None if args.html_only else find_chrome()

    for slug, md_path in DEFAULT_PREPRINTS:
        html_text = render_markdown_to_html(md_path)
        html_out = out_dir / f"{slug}.html"
        html_out.write_text(html_text, encoding="utf-8")
        n_svgs = html_text.count('<figure class="preprint-figure">')
        print(f"Wrote {html_out} ({len(html_text):,} bytes, {n_svgs} inlined SVGs)")
        if chrome_bin:
            pdf_out = out_dir / f"{slug}.pdf"
            print_html_to_pdf(html_out, pdf_out, chrome_bin)
            print(f"Wrote {pdf_out} ({pdf_out.stat().st_size:,} bytes)")
        elif not args.html_only:
            print("  (Chrome not found; skipped PDF export)")


if __name__ == "__main__":
    main()
