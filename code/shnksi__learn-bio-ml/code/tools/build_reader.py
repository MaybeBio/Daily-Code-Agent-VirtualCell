"""Rebuild the portable, serverless reader from the Markdown lessons and study menu."""
import base64
import html
import json
from pathlib import Path
import re
import sys

import markdown
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from bioml.data import load_study

escape = html.escape
sections = json.loads((ROOT / "reader" / "contents.json").read_text())
units = [u for _, _, items in sections for u in items]
nav = [
    '<a href="#overview">Course overview</a>',
    '<a href="#combined">Biology + ML study order</a>',
    '<a href="#setup">Set up the workbench</a>',
    '<a href="#guide">Study guide &amp; frontier tracks</a>',
]
tracks, pages = [], []
sources = {
    "01": "foundations", "02": "foundations", "03": "foundations", "04": "foundations", "05": "foundations",
    "06": "attention", "07": "genomics", "08": "systems", "09": "imaging", "10": "singlecell",
    "11": "spatial", "12": "spatial", "13": "structure", "14": "attention", "15": "uncertainty", "16": "capstone",
}


def protect_math(text):
    """Extract display $$...$$ and inline $...$ outside code blocks before Markdown parsing."""
    stash = {}

    def put(markup):
        token = f"MATHSTASH{len(stash)}END"
        stash[token] = markup
        return token

    # Protect fenced code blocks and inline code spans untouched.
    code_pat = re.compile(r"(```[\s\S]*?```|`[^`\n]+`)")
    parts = code_pat.split(text)
    for i in range(0, len(parts), 2):
        seg = parts[i]
        seg = re.sub(
            r"\$\$([\s\S]+?)\$\$",
            lambda m: put(f'<div class="math-display" data-tex="{escape(m.group(1).strip(), quote=True)}"></div>'),
            seg,
        )
        seg = re.sub(
            r"(?<!\\)\$([^\s$](?:[^$\n]*?[^\s$])?)\$",
            lambda m: put(f'<span class="math-inline" data-tex="{escape(m.group(1), quote=True)}"></span>'),
            seg,
        )
        parts[i] = seg
    return "".join(parts), stash


_FIG_COUNTER = 0


def _render_figures(doc: str, md_path: str, stash: dict[str, str]) -> str:
    """Wrap standalone images in styled <figure> cards, inlining SVGs/images for portable offline + live serving."""
    global _FIG_COUNTER
    base_dir = (ROOT / md_path).parent

    def repl(m: re.Match) -> str:
        global _FIG_COUNTER
        tag = m.group(1)
        src_m = re.search(r'src="([^"]+)"', tag)
        alt_m = re.search(r'alt="([^"]*)"', tag)
        if not src_m:
            return m.group(0)
        src = html.unescape(src_m.group(1))
        alt_raw = html.unescape(alt_m.group(1)) if alt_m else ""
        resolved = (base_dir / src).resolve()
        if not (resolved.is_file() and resolved.is_relative_to(ROOT)):
            return m.group(0)

        _FIG_COUNTER += 1
        prefix = f"fig{_FIG_COUNTER}-"
        cap_html = markdown.markdown(alt_raw)
        cap_html = re.sub(r"^<p>([\s\S]*)</p>$", r"\1", cap_html.strip())
        plain_alt = alt_raw
        for tok, mk in stash.items():
            if tok in plain_alt:
                tex_m = re.search(r'data-tex="([^"]*)"', mk)
                plain_alt = plain_alt.replace(tok, html.unescape(tex_m.group(1)) if tex_m else "")
        plain_alt = re.sub(r"[*`$]", "", plain_alt)

        if resolved.suffix.lower() == ".svg":
            svg = resolved.read_text(encoding="utf-8")
            svg = svg.replace('id="ml-arr-', f'id="{prefix}ml-arr-')
            svg = svg.replace('url(#ml-arr-', f'url(#{prefix}ml-arr-')
            media = f'<div class="fig-svg">{svg}</div>'
        else:
            mime = "image/jpeg" if resolved.suffix.lower() in (".jpg", ".jpeg") else "image/png"
            b64 = base64.b64encode(resolved.read_bytes()).decode("ascii")
            media = f'<img src="data:{mime};base64,{b64}" alt="{escape(plain_alt, quote=True)}" loading="lazy">'
        cap = f"<figcaption>{cap_html}</figcaption>" if alt_raw.strip() else ""
        return f'<figure class="course-figure">{media}{cap}</figure>'

    return re.sub(r"<p>(<img\b[^>]+/?>)</p>", repl, doc)


def _slugify(text: str) -> str:
    plain = re.sub(r"<[^>]+>", "", text)
    plain = html.unescape(plain).lower()
    plain = re.sub(r"[^a-z0-9]+", "-", plain).strip("-")
    return plain or "section"


def _add_heading_ids(doc: str, page_slug: str):
    """Attach unique id attributes to every <h2> and return (html, [(id, plain_label), ...])."""
    seen = {}
    toc = []

    def repl(m: re.Match) -> str:
        inner = m.group(1)
        plain = html.unescape(re.sub(r"<[^>]+>", "", inner)).strip()
        base = f"{page_slug}-{_slugify(plain)}"
        n = seen.get(base, 0)
        seen[base] = n + 1
        hid = base if n == 0 else f"{base}-{n}"
        toc.append((hid, plain))
        return f'<h2 id="{hid}">{inner}</h2>'

    updated = re.sub(r"<h2>([\s\S]*?)</h2>", repl, doc)
    return updated, toc


def convert(path):
    raw, stash = protect_math((ROOT / path).read_text())
    doc = markdown.markdown(raw, extensions=["fenced_code", "tables", "md_in_html"])
    doc = _render_figures(doc, path, stash)
    for token, markup in stash.items():
        doc = doc.replace(f"<p>{token}</p>", markup).replace(token, markup)
    doc = doc.replace('href="index.html#', 'href="#')
    for src_href, dst_href in [
        ('href="COMBINED-PATH.md"', 'href="#combined"'),
        ('href="../COMBINED-PATH.md"', 'href="#combined"'),
        ('href="STUDY-GUIDE.md"', 'href="#guide"'),
        ('href="../STUDY-GUIDE.md"', 'href="#guide"'),
        ('href="MODEL-CARD.md"', 'href="#model-card"'),
        ('href="../MODEL-CARD.md"', 'href="#model-card"'),
        ('href="VERIFICATION.md"', 'href="#verification"'),
        ('href="SETUP.md"', 'href="#setup"'),
    ]:
        doc = doc.replace(src_href, dst_href)
    doc = doc.replace('href="../learn-genomics/', 'target="_blank" rel="noopener" href="../learn-genomics/')
    return doc.replace("<table>", '<div class="table-wrap"><table>').replace("</table>", "</table></div>")


for group, title, items in sections:
    nav.append(f'<p class="group">{group} · {escape(title)}</p>')
    rows = []
    for label, slug, name, intro, bio, time in items:
        nav.append(f'<a href="#{slug}" data-nav-unit="{slug}"><small>{label}</small><span>{escape(name)}</span></a>')
        rows.append(
            f'<a class="lesson-row" href="#{slug}"><small>{label}</small>'
            f'<span><b>{escape(name)}</b><span class="sub">{escape(intro)}</span></span>'
            f'<small>{time}</small></a>'
        )
    tracks.append(f'<div class="track"><h3>{group} · {escape(title)}</h3>{"".join(rows)}</div>')

workshops = json.loads((ROOT / "reader/workshops.json").read_text())
assert set(workshops) == {unit[0] for unit in units}

for i, (label, slug, name, intro, bio, time) in enumerate(units):
    if i > 0:
        prev_label, prev_slug, prev_name = units[i - 1][0], units[i - 1][1], units[i - 1][2]
        prev_link = f'<a class="nav-step" href="#{prev_slug}">← {prev_label} · {escape(prev_name)}</a>'
    else:
        prev_link = '<a class="nav-step" href="#overview">← Course overview</a>'

    if i + 1 < len(units):
        next_label, next_slug, next_name = units[i + 1][0], units[i + 1][1], units[i + 1][2]
        next_link = f'<a class="nav-step nav-next" href="#{next_slug}">{next_label} · {escape(next_name)} →</a>'
    else:
        next_link = '<a class="nav-step nav-next" href="#guide">Frontier tracks &amp; rubric →</a>'

    footer = (
        f'<footer class="lesson-footer">'
        f'{prev_link}'
        f'<button class="secondary" data-toggle="{slug}">Mark as studied</button>'
        f'{next_link}'
        f'</footer>'
    )
    related = f'<p class="related-links"><a href="bioml/{sources[label]}.py">Experiment source</a> &nbsp;·&nbsp; <a href="practice/learner.py">Editable workbook</a>'
    if label in ("03", "06", "07", "10", "13", "14"):
        related += ' &nbsp;·&nbsp; <a href="practice/builders.py">From-scratch builder</a>'
    if label == "16":
        related += ' &nbsp;·&nbsp; <a href="#model-card">Model card</a>'
    related += "</p>"

    article = convert("lessons/" + slug + ".md")

    # Place the interactive workshop AFTER the conceptual reading — right before the bench/terminal section.
    workshop_block = (
        f'<h2>Interactive workshop</h2>'
        f'<p class="workshop-lead">Now that you have the concepts, test them directly. '
        f'Move through <b>1 Predict</b>, <b>2 Build</b>, <b>3 Run</b>, and <b>4 Evaluate</b> — '
        f'every local run saves under <code>runs/reader/</code>.</p>'
        f'<div class="workshop" data-workshop="{label}" aria-label="Guided workshop"></div>'
    )
    bench_pat = re.compile(r"<h2>(At the bench|Run the frozen study[^<]*|Hand in)</h2>")
    match = bench_pat.search(article)
    if match:
        article = article[:match.start()] + workshop_block + article[match.start():]
    else:
        article = article + workshop_block

    article, toc = _add_heading_ids(article, slug)

    # Build a compact on-page jump strip right below the title (and before-this blockquote if present).
    toc_links = []
    for hid, heading_label in toc:
        is_ws = heading_label == "Interactive workshop"
        cls = ' class="toc-chip toc-workshop"' if is_ws else ' class="toc-chip"'
        text = "Workshop ↓" if is_ws else heading_label
        toc_links.append(f'<button type="button"{cls} data-jump="{hid}">{escape(text)}</button>')
    toc_html = (
        f'<nav class="page-toc" aria-label="In this lesson">'
        f'<span class="toc-label">In this lesson</span>'
        f'<div class="toc-chips">{"".join(toc_links)}</div>'
        f'</nav>'
    )

    h1_end = article.find("</h1>")
    if h1_end != -1:
        insert_at = h1_end + len("</h1>")
        # If immediately followed by a metadata blockquote (e.g., Before this / Biology companion), place TOC after it.
        after = article[insert_at:]
        bq = re.match(r"\s*<blockquote>[\s\S]*?</blockquote>", after)
        if bq:
            insert_at += bq.end()
        reading = article[:insert_at] + toc_html + article[insert_at:]
    else:
        reading = toc_html + article

    pages.append(
        f'<section class="page" id="{slug}" data-unit="{label}" hidden>'
        f'<div class="meta">Unit {label} of {len(units)} &nbsp; / &nbsp; {escape(bio)} &nbsp; / &nbsp; {time}</div>'
        f'{reading}{related}{footer}</section>'
    )

for slug, title, file in [
    ("combined", "Two-course itinerary", "COMBINED-PATH.md"),
    ("setup", "Workbench", "SETUP.md"),
    ("guide", "Study path & frontier tracks", "STUDY-GUIDE.md"),
    ("model-card", "Assessment", "MODEL-CARD.md"),
    ("verification", "Benchmarks", "VERIFICATION.md"),
]:
    pages.append(
        f'<section class="page" id="{slug}" hidden><div class="meta">{title}</div>'
        f'{convert(file)}<a class="secondary" href="#overview">← Course overview</a></section>'
    )
nav.extend(['<p class="group">Reference</p>', '<a href="#model-card">Model-card template</a>', '<a href="#verification">Local validation</a>'])

s = load_study()
idx = s.split["train"]
pair = s.x[idx][:, [s.features.index("DYRK1A_N"), s.features.index("SOD1_N")]]
valid = np.isfinite(pair).all(1)
pair, y, mice = pair[valid], s.y[idx][valid], s.mouse[idx][valid]
rows = [[round(float(a), 5), round(float(b), 5), int(k)] for (a, b), k in zip(pair, y)]
means = []
for m in np.unique(mice):
    selected = mice == m
    a, b = pair[selected].mean(0)
    means.append([round(float(a), 5), round(float(b), 5), int(y[selected][0])])
lo, hi = np.floor(pair.min(0) * 10) / 10, np.ceil(pair.max(0) * 10) / 10
plot = dict(rows=rows, mice=means, minX=float(lo[0]), maxX=float(hi[0]), minY=float(lo[1]), maxY=float(hi[1]))

step_walkthrough_js = (ROOT / "reader/step-walkthrough.js").read_text(encoding="utf-8")
markup = f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Biological Machine Learning</title><link rel="stylesheet" href="reader/katex/katex.min.css"><link rel="stylesheet" href="reader/style.css"><link rel="stylesheet" href="reader/workshop.css"></head><body>
<a class="skip" href="#main">Skip to content</a>
<header><a class="brand" href="#overview"><span aria-hidden="true" class="mark">{'<i></i>'*9}</span>Biological Machine Learning</a><div class="header-right"><a class="course-switch" data-bio-home href="https://course.shnksi.com/">← Genetics &amp; Genomics</a><span id="completion"></span><button id="menu" aria-expanded="false" aria-controls="sidebar">Contents</button></div><div class="read-progress" aria-hidden="true"><span id="read-progress-bar"></span></div></header>
<div class="frame"><aside id="sidebar"><nav aria-label="Course contents">{''.join(nav)}</nav></aside><main id="main" tabindex="-1">
<section id="overview"><div class="home-grid"><div><div class="eyebrow">Companion to <a data-bio-home href="https://course.shnksi.com/">Learn Genomics</a> · No prior ML assumed</div><h1>Biological Machine Learning</h1><p class="intro">Learn machine learning for biology from first principles — starting with how data splits work, then building models across genomes, proteins, single cells, and 3D structures.</p><a id="start" class="primary" href="#01-experimental-unit">Start Unit 01 →</a> &nbsp; <a href="#combined">Biology + ML study order</a><p class="route-link"><a data-live-home href="http://127.0.0.1:8769/">Open live workshops on this Mac →</a></p></div>
<div class="plot-panel"><h2>Why Unit 01 starts with 72 mice</h2><p>Each dot compares two brain proteins (DYRK1A and SOD1) measured in mice — control in blue, Ts65Dn trisomy in green. Toggle below to see 40 training mice vs. their ~600 repeated readings.</p><svg viewBox="0 0 330 196" role="img" aria-label="Scatterplot of two protein measurements in the training mice. Toggle to compare individual replicates and animal means."><path class="axis" fill="none" d="M40 18 V166 H317"/><g id="points"></g><text x="45" y="181">{lo[0]:.1f}</text><text x="300" y="181">{hi[0]:.1f}</text><text x="163" y="188" text-anchor="middle">DYRK1A protein level</text><text x="31" y="32" text-anchor="end">{hi[1]:.1f}</text><text x="31" y="163" text-anchor="end">{lo[1]:.1f}</text><text x="13" y="100" text-anchor="middle" transform="rotate(-90 13 100)">SOD1 protein level</text></svg><div class="segment" aria-label="Plot unit"><button data-plot="mice">One dot per mouse</button><button data-plot="rows">All 15 readings per mouse</button></div><p aria-live="polite" id="plot-caption"></p></div></div>
<div class="how-strip" aria-label="How each lesson works"><div><span class="how-num">1</span><b>Read the concept first</b><p>Plain-English intuition and real biology context before any equations or code.</p></div><div><span class="how-num">2</span><b>Run the interactive workshop</b><p>Predict the outcome, configure the build in your browser, and run locally with PyTorch to inspect real numbers.</p></div><div><span class="how-num">3</span><b>Write &amp; verify code</b><p>Lock it in with short numerical checks in <code>practice/learner.py</code> and 6 PyTorch builds.</p></div></div>
<h2 class="home-title">Course map · 16 units &amp; 6 builders</h2>{''.join(tracks)}</section>{''.join(pages)}</main></div>
<noscript><p>Open README.md for the full Markdown course and setup guide.</p></noscript>
<script id="measure-data" type="application/json">{json.dumps(plot,separators=(',',':'))}</script><script id="workshop-data" type="application/json">{json.dumps(workshops,separators=(',',':'))}</script><script src="reader/katex/katex.min.js"></script><script src="reader/app.js"></script><script src="reader/workshop.js"></script><script>{step_walkthrough_js}</script></body></html>"""
(ROOT / "index.html").write_text(markup)
print(f"Built {len(units)} study units and five reference pages.")
