"""Shared publication-grade SVG kit matching learn-bio-ml's editorial palette."""
from __future__ import annotations
import html
import math
from pathlib import Path

INK = "#182b2a"
SOFT = "#425651"
FAINT = "#647872"
RULE = "#cfd8ce"
RULE_LT = "#e4eae2"
PANEL = "#f7f8f2"
SUNK = "#edf2e7"

TEAL = "#195c4f"
TEAL_DK = "#12453b"
TEAL_BG = "#e6f2ef"
AMBER = "#b45309"
AMBER_BG = "#fef3c7"
BLUE = "#1d4ed8"
BLUE_DK = "#1e40af"
BLUE_BG = "#eff6ff"
ROSE = "#be123c"
ROSE_DK = "#9f1239"
ROSE_BG = "#fff1f2"
PURPLE = "#6d28d9"
PURPLE_BG = "#f5f3ff"
GREEN = "#15803d"
GREEN_BG = "#f0fdf4"

FONT_UI = "'DM Sans', -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif"
FONT_MONO = "'IBM Plex Mono', ui-monospace, 'SFMono-Regular', Menlo, monospace"


def esc(s: str) -> str:
    return html.escape(str(s), quote=True)


def normal_pdf(x: float, mu: float = 0.0, sigma: float = 1.0) -> float:
    return math.exp(-0.5 * ((x - mu) / sigma) ** 2) / (sigma * math.sqrt(2.0 * math.pi))


class Canvas:
    def __init__(self, w: int = 760, h: int = 360, title: str = "", subtitle: str = ""):
        self.w = w
        self.h = h
        self.title = title
        self.subtitle = subtitle
        self.els: list[str] = []
        self.defs: list[str] = [
            f'<marker id="ml-arr-ink" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse"><path d="M1,1.5 L8.5,5 L1,8.5 Z" fill="{SOFT}"/></marker>',
            f'<marker id="ml-arr-teal" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse"><path d="M1,1.5 L8.5,5 L1,8.5 Z" fill="{TEAL}"/></marker>',
            f'<marker id="ml-arr-amber" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse"><path d="M1,1.5 L8.5,5 L1,8.5 Z" fill="{AMBER}"/></marker>',
            f'<marker id="ml-arr-blue" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse"><path d="M1,1.5 L8.5,5 L1,8.5 Z" fill="{BLUE}"/></marker>',
            f'<marker id="ml-arr-rose" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse"><path d="M1,1.5 L8.5,5 L1,8.5 Z" fill="{ROSE}"/></marker>',
            f'<marker id="ml-arr-purple" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse"><path d="M1,1.5 L8.5,5 L1,8.5 Z" fill="{PURPLE}"/></marker>',
        ]

    def add(self, s: str):
        self.els.append(s)

    def rect(self, x, y, w, h, fill="#ffffff", stroke="none", sw=1.5, rx=6, dash="", opacity=1.0):
        extra = f' stroke-dasharray="{dash}"' if dash else ""
        op = f' opacity="{opacity}"' if opacity < 1.0 else ""
        self.add(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{rx}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{extra}{op}/>')

    def circle(self, cx, cy, r, fill=TEAL, stroke="none", sw=1.5, dash="", opacity=1.0):
        extra = f' stroke-dasharray="{dash}"' if dash else ""
        op = f' opacity="{opacity}"' if opacity < 1.0 else ""
        self.add(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r:.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{extra}{op}/>')

    def ellipse(self, cx, cy, rx, ry, fill=TEAL_BG, stroke=TEAL, sw=1.5, opacity=1.0):
        op = f' opacity="{opacity}"' if opacity < 1.0 else ""
        self.add(f'<ellipse cx="{cx:.1f}" cy="{cy:.1f}" rx="{rx:.1f}" ry="{ry:.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{op}/>')

    def line(self, x1, y1, x2, y2, stroke=RULE, sw=1.5, dash="", marker="", opacity=1.0):
        extra = f' stroke-dasharray="{dash}"' if dash else ""
        mk = f' marker-end="url(#{marker})"' if marker else ""
        op = f' opacity="{opacity}"' if opacity < 1.0 else ""
        self.add(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{stroke}" stroke-width="{sw}" stroke-linecap="round"{extra}{mk}{op}/>')

    def path(self, d, fill="none", stroke=TEAL, sw=2.0, dash="", marker="", opacity=1.0):
        extra = f' stroke-dasharray="{dash}"' if dash else ""
        mk = f' marker-end="url(#{marker})"' if marker else ""
        op = f' opacity="{opacity}"' if opacity < 1.0 else ""
        self.add(f'<path d="{d}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" stroke-linecap="round" stroke-linejoin="round"{extra}{mk}{op}/>')

    def polygon(self, pts, fill=TEAL_BG, stroke=TEAL, sw=1.4, dash="", opacity=1.0):
        pstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        extra = f' stroke-dasharray="{dash}"' if dash else ""
        op = f' opacity="{opacity}"' if opacity < 1.0 else ""
        self.add(f'<polygon points="{pstr}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" stroke-linejoin="round"{extra}{op}/>')

    def polyline(self, pts, stroke=TEAL, sw=2.2, dash="", fill="none", opacity=1.0):
        pstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        extra = f' stroke-dasharray="{dash}"' if dash else ""
        op = f' opacity="{opacity}"' if opacity < 1.0 else ""
        self.add(f'<polyline points="{pstr}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" stroke-linecap="round" stroke-linejoin="round"{extra}{op}/>')

    def text(self, x, y, s, size=12, weight="500", fill=INK, anchor="start", mono=False, italic=False, rotate=0):
        fam = FONT_MONO if mono else FONT_UI
        it = ' font-style="italic"' if italic else ""
        tr = f' transform="rotate({rotate} {x:.1f} {y:.1f})"' if rotate else ""
        self.add(f'<text x="{x:.1f}" y="{y:.1f}" font-family="{fam}" font-size="{size}" font-weight="{weight}" fill="{fill}" text-anchor="{anchor}"{it}{tr}>{esc(s)}</text>')

    def multiline(self, x, y, lines, size=10.5, lh=15, weight="500", fill=SOFT, anchor="start", mono=False):
        for i, ln in enumerate(lines):
            if ln:
                self.text(x, y + i * lh, ln, size=size, weight=weight, fill=fill, anchor=anchor, mono=mono)

    def box(self, x, y, w, h, title, lines=(), fill=PANEL, stroke=RULE, title_fill=INK, rx=8, title_size=11.5, body_size=9.8):
        self.rect(x, y, w, h, fill=fill, stroke=stroke, sw=1.4, rx=rx)
        if lines:
            self.text(x + w / 2, y + 20, title, size=title_size, weight="700", fill=title_fill, anchor="middle")
            self.multiline(x + w / 2, y + 36, lines, size=body_size, lh=14.5, fill=SOFT, anchor="middle")
        else:
            self.text(x + w / 2, y + h / 2 + 4, title, size=title_size, weight="700", fill=title_fill, anchor="middle")

    def pill(self, x, y, w, h, label, fill=TEAL_BG, stroke=TEAL, text_fill=TEAL_DK, size=9.8, mono=False):
        self.rect(x, y, w, h, fill=fill, stroke=stroke, sw=1.2, rx=h / 2)
        self.text(x + w / 2, y + h / 2 + 3.6, label, size=size, weight="700", fill=text_fill, anchor="middle", mono=mono)

    def arrow(self, x1, y1, x2, y2, color="ink", sw=1.8, dash=""):
        cmap = {"ink": SOFT, "teal": TEAL, "amber": AMBER, "blue": BLUE, "rose": ROSE, "purple": PURPLE}
        self.line(x1, y1, x2, y2, stroke=cmap[color], sw=sw, dash=dash, marker=f"ml-arr-{color}")

    def panel_box(self, x, y, w, h, header="", fill=PANEL, stroke=RULE_LT, header_fill=TEAL_DK):
        self.rect(x, y, w, h, fill=fill, stroke=stroke, sw=1.2, rx=10)
        if header:
            self.text(x + 12, y + 20, header, size=11, weight="700", fill=header_fill)

    def axes(self, x, y, w, h, xlabel="", ylabel="", xticks=(), yticks=()):
        self.line(x, y - h, x, y, stroke=SOFT, sw=1.5)
        self.line(x, y, x + w, y, stroke=SOFT, sw=1.5)
        for frac, lbl in xticks:
            tx = x + frac * w
            self.line(tx, y, tx, y + 5, stroke=SOFT, sw=1.2)
            self.text(tx, y + 16, lbl, size=9.5, fill=FAINT, anchor="middle", mono=True)
        for frac, lbl in yticks:
            ty = y - frac * h
            self.line(x - 5, ty, x, ty, stroke=SOFT, sw=1.2)
            self.line(x + 1, ty, x + w, ty, stroke=RULE_LT, sw=0.8, dash="3,3")
            self.text(x - 8, ty + 3.5, lbl, size=9.5, fill=FAINT, anchor="end", mono=True)
        if xlabel:
            self.text(x + w / 2, y + 32, xlabel, size=10, weight="600", fill=SOFT, anchor="middle")
        if ylabel:
            self.text(x - 34, y - h / 2, ylabel, size=10, weight="600", fill=SOFT, anchor="middle", rotate=-90)

    def render(self) -> str:
        header = []
        if self.title:
            header.append(f'<text x="24" y="30" font-family="{FONT_UI}" font-size="14.5" font-weight="700" fill="{INK}">{esc(self.title)}</text>')
        if self.subtitle:
            header.append(f'<text x="24" y="48" font-family="{FONT_UI}" font-size="10.8" font-weight="500" fill="{FAINT}">{esc(self.subtitle)}</text>')
        body = "\n  ".join(header + self.els)
        defs = "\n    ".join(self.defs)
        return (
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {self.w} {self.h}" width="{self.w}" height="{self.h}" role="img" aria-label="{esc(self.title)}">\n'
            f'  <defs>\n    {defs}\n  </defs>\n'
            f'  <rect x="0" y="0" width="{self.w}" height="{self.h}" rx="12" fill="#ffffff"/>\n'
            f'  {body}\n'
            f'</svg>\n'
        )

    def save(self, path: Path):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(self.render(), encoding="utf-8")
