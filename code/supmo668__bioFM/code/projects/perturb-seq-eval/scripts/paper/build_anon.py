#!/usr/bin/env python3
"""Build the anonymised manuscript for a double-blind venue (C7 of
airdlc/context/perturb-seq-peer-review/AND.md, decision D4; PLAN task 4.1).

    build_anon.py [--style tmlr] [--out build/anon] [--package SLUG]

One source: `paper/paper.tex` reads `\\paperanon` (sets `\\anontrue`: the author block and the
self-links drop out) and `\\venuepreamble` / `\\venuebst` (the venue's stylefile in place of the
article layout). This script copies the paper sources and the vendored stylefile
(`paper/styles/<style>/`, unedited) into `<out>/src`, writes a wrapper `paper_anon.tex` that
defines those three macros and inputs `paper.tex`, and compiles it with tectonic. It then reads
the built PDF's text and metadata (pdftotext, pdfinfo), runs T4.3 on them (`check.py anon`) and
reports the main-body page count in TMLR's measure ("main content, before references", TMLR FAQ):
the full pages before the one on which the References begin, plus the part of that page above the
References heading, read from the word positions `pdftotext -bbox-layout` gives (CONA-206). The
count is written to `<out>/page_count.json` beside the PDF.

With `--package SLUG` and a clean T4.3, the PDF is copied to
`paper/peer_review/package/SLUG/manuscript.pdf`.

Resources: tectonic, pdftotext and pdfinfo (poppler). A missing one stops the build (exit 2)
and is named; nothing is built another way.
"""

from __future__ import annotations

import argparse
import html
import importlib.util
import json
import math
import re
import shutil
import statistics
import subprocess
import sys
from collections import Counter
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[2]
PAPER = PROJECT / "paper"
TOOLS = ("tectonic", "pdftotext", "pdfinfo")
# Kept out of the build copy: the peer-review deliverables, the stylefiles (copied flat below)
# and the products of an earlier named build.
SKIP = ("peer_review", "styles", "paper.pdf", "paper.aux", "paper.log", "paper.bbl", "paper.blg")


def _check_module():
    spec = importlib.util.spec_from_file_location(
        "peer_review_check_for_build", PROJECT / "scripts" / "peer_review" / "check.py"
    )
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod  # its dataclasses look their module up while it loads
    try:
        spec.loader.exec_module(mod)
    finally:
        sys.modules.pop(spec.name, None)
    return mod


def wrapper_tex(style: str) -> str:
    """The wrapper that turns the one source into the venue's anonymised build."""
    return "\n".join(
        [
            "% Written by scripts/paper/build_anon.py; not a source file.",
            r"\def\paperanon{}",
            rf"\def\venuepreamble{{\usepackage{{{style}}}}}",
            rf"\def\venuebst{{{style}}}",
            r"\input{paper}",
            "",
        ]
    )


def references_page(text: str) -> int | None:
    """The page (1-based, pages split on form feeds as pdftotext writes them) of the last line
    reading exactly "References": the bibliography heading, where the main body ends. None when
    there is none. It says where the References begin, not how long the main body is: see
    main_body_measure."""
    found = None
    for i, page in enumerate(text.split("\f"), start=1):
        if any(line.strip() == "References" for line in page.splitlines()):
            found = i
    return found


# A heading this close to the top of the text area is a page that opens with the References: the
# space above it is the heading's own skip, not main-body text.
TOP_SKIP = 0.02
# A running header or footer: a line in the top or bottom tenth of the page.
MARGIN = 0.10

_NUM = r"-?\d+(?:\.\d*)?"
_PAGE_RE = re.compile(r"<page\b(?P<attrs>[^>]*)>(?P<body>.*?)</page>", re.DOTALL)
_LINE_RE = re.compile(r"<line\b(?P<attrs>[^>]*)>(?P<body>.*?)</line>", re.DOTALL)
_WORD_RE = re.compile(r"<word\b[^>]*>(.*?)</word>", re.DOTALL)


def _attr(attrs: str, name: str) -> float | None:
    """One numeric attribute of a tag, in whatever order pdftotext writes them."""
    m = re.search(rf'\b{name}="({_NUM})"', attrs)
    return float(m.group(1)) if m else None


def _lines(bbox: str) -> list[list[tuple[str, float, float]]] | None:
    """Per page, the (text, yMin, yMax) of each line in `pdftotext -bbox-layout` output, with the
    running header and footer left out: a line in the top or bottom tenth of the page that is only
    a page number, or recurs there on half the pages or more (on a one-page document, on that
    page). None when the output is not that."""
    # Read with patterns, not an XML parser: pdftotext writes word text as it finds it, and one
    # control character in a word makes the whole document ill-formed XML.
    pages: list[tuple[float, list[tuple[str, float, float]]]] = []
    for pm in _PAGE_RE.finditer(bbox):
        lines = []
        for lm in _LINE_RE.finditer(pm.group("body")):
            y0, y1 = _attr(lm.group("attrs"), "yMin"), _attr(lm.group("attrs"), "yMax")
            if y0 is None or y1 is None:
                continue
            words = [html.unescape(w) for w in _WORD_RE.findall(lm.group("body"))]
            lines.append((" ".join(words).strip(), y0, y1))
        pages.append((_attr(pm.group("attrs"), "height") or 0.0, lines))
    if not pages:
        return None

    def in_margin(height: float, y0: float, y1: float) -> bool:
        return height > 0 and (y1 <= MARGIN * height or y0 >= (1 - MARGIN) * height)

    seen: Counter[str] = Counter()
    for h, lines in pages:
        seen.update({t for t, y0, y1 in lines if in_margin(h, y0, y1)})
    need = 1 if len(pages) == 1 else max(2, math.ceil(len(pages) / 2))
    recurring = {t for t, n in seen.items() if n >= need}
    return [
        [
            (t, y0, y1)
            for t, y0, y1 in lines
            if not (in_margin(h, y0, y1) and (t in recurring or re.fullmatch(r"\d+", t)))
        ]
        for h, lines in pages
    ]


def references_position(bbox: str) -> tuple[int, float] | None:
    """Where the References begin: (page, fraction of the text area above the heading). The
    heading is the last line reading exactly "References". The text area runs from the top of a
    body page's first line to the foot of its last, taken over the pages before (the low median
    of their tops, the high median of their feet, so a short float page does not set it); with no
    page before, on the References page itself. None when the output cannot be read or there is
    no heading."""
    pages = _lines(bbox)
    if not pages:
        return None
    where = None
    for i, lines in enumerate(pages):
        for t, y0, _ in lines:
            if t == "References":
                where = (i, y0)
    if where is None:
        return None
    i, heading = where
    frames = [ln for ln in pages[:i] if ln] or [pages[i]]
    top = statistics.median_low([min(y0 for _, y0, _ in ln) for ln in frames])
    foot = statistics.median_high([max(y1 for _, _, y1 in ln) for ln in frames])
    frac = (heading - top) / (foot - top) if foot > top else 0.0
    return i + 1, min(1.0, max(0.0, frac))


def main_body_measure(page: int, fraction: float) -> dict:
    """The main body in TMLR's measure (FAQ: "up to 12 pages (main content, before references)"):
    `pages` is the full pages before the References page plus the fraction of it above them;
    `tmlr_pages` is the pages the main content reaches into (at least 1), the number set
    against 12."""
    frac = 0.0 if fraction < TOP_SKIP else fraction
    length = (page - 1) + frac
    tmlr = max(1, page - 1 + (1 if frac > 0 else 0))
    return {
        "references_page": page,
        "fraction_of_references_page": round(frac, 3),
        "pages": round(length, 2),
        "tmlr_pages": tmlr,
        "within_12": tmlr <= 12,
    }


def page_report(text: str, bbox: str | None) -> tuple[str, dict | None]:
    """The page-count line for the build log, and the measure (None when not measured)."""
    pos = references_position(bbox) if bbox else None
    if pos is not None:
        m = main_body_measure(*pos)
        verdict = (
            "within TMLR's 12" if m["within_12"] else "over TMLR's 12 (longer review timescale)"
        )
        line = (
            f"main body: {m['tmlr_pages']} pages, main content before references, {verdict}; "
            f"it fills {m['pages']} pages: the References begin "
            f"{m['fraction_of_references_page']:.0%} of the way down page {m['references_page']}"
        )
        return line, m
    page = references_page(text)
    if page is None:
        return "main body: not measured (no References heading found in the text)", None
    line = (
        f"main body: not measured on the page (no word positions); the References begin on page "
        f"{page}, so the main content runs to page {page - 1} or into page {page}"
    )
    return line, None


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--style", default="tmlr", help="vendored stylefile under paper/styles/")
    ap.add_argument("--out", type=Path, default=PROJECT / "build" / "anon")
    ap.add_argument("--package", help="venue slug: copy a clean build into its package")
    args = ap.parse_args(argv)

    missing = [t for t in TOOLS if shutil.which(t) is None]
    if missing:
        print(f"missing resource: {', '.join(missing)} not found on PATH; nothing was built")
        return 2
    style_dir = PAPER / "styles" / args.style
    if not style_dir.is_dir():
        print(f"missing resource: stylefile {style_dir} not found; nothing was built")
        return 2

    out = args.out.resolve()
    src = out / "src"
    if src.exists():
        shutil.rmtree(src)
    shutil.copytree(PAPER, src, ignore=lambda d, names: [n for n in names if n in SKIP])
    for f in style_dir.iterdir():
        if f.suffix in (".sty", ".bst", ".cls"):
            shutil.copy2(f, src / f.name)
    (src / "paper_anon.tex").write_text(wrapper_tex(args.style))

    r = subprocess.run(
        ["tectonic", "--keep-logs", "paper_anon.tex"],
        cwd=src,
        capture_output=True,
        text=True,
        check=False,
    )
    built = src / "paper_anon.pdf"
    if r.returncode or not built.is_file():
        print(f"tectonic failed (exit {r.returncode}); see {src / 'paper_anon.log'}")
        print(r.stdout[-2000:] + r.stderr[-2000:])
        return 1
    pdf = out / "paper.pdf"
    shutil.copy2(built, pdf)

    text = subprocess.run(
        ["pdftotext", "-enc", "UTF-8", str(pdf), "-"], capture_output=True, check=True
    ).stdout.decode("utf-8", "replace")
    (out / "paper.txt").write_text(text)
    bbox = subprocess.run(
        ["pdftotext", "-bbox-layout", "-enc", "UTF-8", str(pdf), "-"],
        capture_output=True,
        check=False,
    )
    bbox_text = bbox.stdout.decode("utf-8", "replace") if bbox.returncode == 0 else None
    if bbox_text is not None:
        (out / "paper.bbox.html").write_text(bbox_text)
    line, measure = page_report(text, bbox_text)
    (out / "page_count.json").write_text(json.dumps(measure, indent=2) + "\n")
    print(f"built {pdf} ({args.style} stylefile)")
    print(line)

    check = _check_module()
    lines: list[str] = []
    code = check.main(
        ["anon", "--root", str(PROJECT.parents[1]), "--pdf", str(pdf)], out=lines.append
    )
    for ln in lines:
        print(ln)
    if code:
        print("T4.3 fails: the build is not anonymous; nothing was packaged")
        return 1
    print("T4.3: clean")
    if args.package:
        dest = PAPER / "peer_review" / "package" / args.package / check.MANUSCRIPT_PDF
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(pdf, dest)
        print(f"packaged {dest}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
