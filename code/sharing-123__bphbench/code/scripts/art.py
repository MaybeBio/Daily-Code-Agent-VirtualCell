"""Draw the README artwork from the published results (python scripts/art.py)."""
import json
import math
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs"
NIGHT, INK, MUTED, GOLD = "#0a050d", "#f3ebe0", "#b4a3b8", "#e8cb8e"
COLOURS = ["#e06b86", "#cda86a", "#c2704f", "#6fb3b8", "#9a7ad6", "#7fae6e", "#e8d9b0", "#d9534f", "#5a4d63"]
STUDY = ["#e06b86", "#cda86a", "#6fb3b8", "#9a7ad6", "#f3ebe0"]
LABELS = {"Epithelial": "Epithelial", "Fibroblast": "Fibroblast", "SmoothMuscle": "Smooth muscle", "Endothelial": "Endothelial",
          "Myeloid": "Myeloid", "Tcell_NK": "T and NK", "Bcell_Plasma": "B and plasma", "Mast": "Mast", "ambiguous": "Ambiguous"}
SERIF = "font-family=\"'Bodoni Moda','Bodoni 72',Didot,Georgia,serif\""
SANS = "font-family=\"'Instrument Sans',-apple-system,'Segoe UI',sans-serif\""
FOIL = ('<linearGradient id="g" x1="0" y1="0" x2="1" y2=".35"><stop offset="0" stop-color="#b48c4e"/>'
        '<stop offset=".3" stop-color="#fff0c4"/><stop offset=".52" stop-color="#c9a262"/>'
        '<stop offset=".76" stop-color="#ffe9b4"/><stop offset="1" stop-color="#a98247"/></linearGradient>')


def svg(name, w, h, body, label):
    (OUT / name).write_text(
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" role="img" aria-label="{label}">'
        f"<defs>{FOIL}</defs>{body}</svg>\n", encoding="utf-8", newline="\n")


def frame(w, h):
    corners = "".join(
        f'<path d="M{x} {y + 26 * dy}V{y}H{x + 26 * dx}" fill="none" stroke="url(#g)" stroke-width="1.5"/>'
        for x, y, dx, dy in ((22, 22, 1, 1), (w - 22, 22, -1, 1), (22, h - 22, 1, -1), (w - 22, h - 22, -1, -1)))
    return (f'<rect width="{w}" height="{h}" rx="6" fill="#0a050d"/>'
            f'<rect x="12" y="12" width="{w - 24}" height="{h - 24}" fill="none" stroke="#cda86a" stroke-opacity=".3"/>{corners}')


def atlas():
    """The published Harmony layout, lineage codes and study codes, as the site ships them."""
    meta = json.loads((ROOT / "web/public/data/results.json").read_text(encoding="utf-8"))
    n = meta["cells"]
    xyz = np.fromfile(ROOT / "web/public/data/layouts.bin", "<i2").reshape(len(meta["layouts"]), n, 3) / 32767
    codes = np.fromfile(ROOT / "web/public/data/codes.bin", "u1").reshape(2, n)
    return meta, xyz, codes


def banner():
    w, h, cx, cy = 1280, 480, 930, 240
    meta, xyz, codes = atlas()
    pts = xyz[meta["layouts"].index("harmony")][:, :2]
    pick = np.random.default_rng(7).choice(len(pts), 1500, replace=False)
    centred = pts - (pts.max(0) + pts.min(0)) / 2
    scale = 176 / np.abs(centred).max()
    groups = [[] for _ in range(7)]
    for k, i in enumerate(pick):
        x, y = centred[i] * scale
        groups[k % 7].append(f'<circle cx="{cx + x:.1f}" cy="{cy - y:.1f}" r="1.7" fill="{COLOURS[codes[0, i]]}"/>')
    cells = "".join(
        f'<g><animate attributeName="opacity" values=".55;1;.55" dur="6s" begin="-{i * .86:.2f}s" repeatCount="indefinite"/>{"".join(g)}</g>'
        for i, g in enumerate(groups))
    rings = "".join(
        f'<ellipse cx="{cx}" cy="{cy}" rx="{rx}" ry="{ry}" fill="none" stroke="url(#g)" stroke-opacity="{o}" transform="rotate({r} {cx} {cy})"/>'
        f'<circle r="{d}" fill="#ffe2a6" transform="rotate({r} {cx} {cy})"><animateMotion dur="{t}s" repeatCount="indefinite" '
        f'path="M{cx - rx} {cy}a{rx} {ry} 0 1 0 {2 * rx} 0a{rx} {ry} 0 1 0-{2 * rx} 0"/></circle>'
        for rx, ry, r, o, d, t in ((262, 92, -17, .6, 4, 16), (238, 150, 24, .32, 3, 23), (284, 60, 7, .24, 2.5, 31)))
    ticks = "".join(
        f'<path d="M{cx + 214 * math.cos(a):.1f} {cy + 214 * math.sin(a):.1f}L{cx + (222 if i % 6 == 0 else 218) * math.cos(a):.1f} '
        f'{cy + (222 if i % 6 == 0 else 218) * math.sin(a):.1f}" stroke="#cda86a" stroke-opacity=".45"/>'
        for i, a in ((i, i * math.pi / 36) for i in range(72)))
    stars = "".join(
        f'<circle cx="{(i * 197.3) % (w - 80) + 40:.0f}" cy="{(i * 89.7) % (h - 80) + 40:.0f}" r="{.6 + i % 3 * .3:.1f}" fill="#ffe2a6" opacity=".25">'
        f'<animate attributeName="opacity" values=".05;.5;.05" dur="{4 + i % 5}s" begin="-{i % 9}s" repeatCount="indefinite"/></circle>'
        for i in range(60))
    glow = ('<defs><radialGradient id="h"><stop offset="0" stop-color="#4a1830" stop-opacity=".85"/><stop offset="1" stop-color="#0a050d" stop-opacity="0"/></radialGradient>'
            '<linearGradient id="s" gradientUnits="userSpaceOnUse" x1="-260" y1="0" x2="0" y2="0"><stop offset="0" stop-color="#fff" stop-opacity="0"/>'
            '<stop offset=".5" stop-color="#fff8e6" stop-opacity=".95"/><stop offset="1" stop-color="#fff" stop-opacity="0"/>'
            '<animate attributeName="x1" values="-260;700;700" keyTimes="0;.45;1" dur="7s" repeatCount="indefinite"/>'
            '<animate attributeName="x2" values="0;960;960" keyTimes="0;.45;1" dur="7s" repeatCount="indefinite"/></linearGradient></defs>')
    word = f'x="74" y="300" {SERIF} font-style="italic" font-size="104"'
    body = (glow + frame(w, h) + f'<ellipse cx="{cx}" cy="{cy}" rx="340" ry="230" fill="url(#h)"/>' + stars + ticks + rings + cells
            + f'<text x="78" y="118" {SERIF} font-style="italic" font-size="22" letter-spacing="3" fill="#dcbc80">bphbench</text>'
            + f'<text x="74" y="208" {SERIF} font-size="78" fill="#f3ebe0">Prostate Cell</text>'
            + f'<text {word} fill="url(#g)">Atlas</text><text {word} fill="url(#s)">Atlas</text>'
            + '<path d="M78 338H300" stroke="#cda86a"/><path d="M312 333l5 5-5 5-5-5z" fill="none" stroke="#e8cb8e"/>'
            + f'<text x="78" y="380" {SANS} font-size="20" fill="#cfc0d2">Does a single-cell representation still work</text>'
            + f'<text x="78" y="408" {SANS} font-size="20" fill="#cfc0d2">on donors and a study it has never seen?</text>')
    svg("banner.svg", w, h, body, "Prostate Cell Atlas, bphbench")


def stats():
    w, h = 1280, 170
    body = frame(w, h)
    items = (("40,354", "cells"), ("59", "donors"), ("8", "public GEO series"), ("5", "studies, one held out"), ("5", "methods compared"))
    for i, (value, label) in enumerate(items):
        x = 140 + i * 250
        body += (f'<text x="{x}" y="92" text-anchor="middle" {SERIF} font-style="italic" font-size="54" fill="url(#g)">{value}</text>'
                 f'<text x="{x}" y="128" text-anchor="middle" {SANS} font-size="17" fill="#cfc0d2">{label}</text>')
        if i:
            body += f'<path d="M{x - 125} 48V122" stroke="#cda86a" stroke-opacity=".3"/>'
    svg("stats.svg", w, h, body, ", ".join(f"{v} {t}" for v, t in items))


def divider():
    body = ('<path d="M120 12H568" stroke="#cda86a" stroke-opacity=".55"/><path d="M712 12H1160" stroke="#cda86a" stroke-opacity=".55"/>'
            '<path d="M640 3l9 9-9 9-9-9z" fill="none" stroke="#cda86a"/><circle cx="640" cy="12" r="2.5" fill="#cda86a"/>'
            '<circle cx="594" cy="12" r="2" fill="#cda86a"/><circle cx="686" cy="12" r="2" fill="#cda86a"/>')
    svg("divider.svg", 1280, 24, body, "")


def pipeline():
    w, h = 1280, 250
    steps = (("Public data", "8 GEO series, 59 donors"), ("Quality control", "40,354 cells, 5 studies"),
             ("Representation", "PCA, Harmony, scVI, Geneformer"), ("Donor-disjoint test", "one study never seen"),
             ("Workbench", "upload your own embedding"))
    body = frame(w, h) + '<path d="M140 100H1140" stroke="#cda86a" stroke-opacity=".5" stroke-dasharray="3 7"/>'
    for i, (title, sub) in enumerate(steps):
        x = 140 + i * 250
        body += (f'<circle cx="{x}" cy="100" r="34" fill="#1b0f1f" stroke="url(#g)" stroke-width="1.5"/>'
                 f'<circle cx="{x}" cy="100" r="28" fill="none" stroke="#cda86a" stroke-opacity=".35"/>'
                 f'<text x="{x}" y="109" text-anchor="middle" {SERIF} font-style="italic" font-size="25" fill="#e8cb8e">{("I", "II", "III", "IV", "V")[i]}</text>'
                 f'<text x="{x}" y="173" text-anchor="middle" {SERIF} font-size="21" fill="#f3ebe0">{title}</text>'
                 f'<text x="{x}" y="201" text-anchor="middle" {SANS} font-size="14" fill="#b4a3b8">{sub}</text>')
    svg("pipeline.svg", w, h, body, "Five stages from public data to the workbench")


def results():
    data = json.loads((ROOT / "web/public/data/results.json").read_text(encoding="utf-8"))
    internal, external = pd.DataFrame(data["internal"]), pd.DataFrame(data["external"])
    tuned = [pd.read_csv(ROOT / f"results/finetune_{k}.csv") for k in ("internal_cv", "external")]
    rows = [(name, internal[internal.method == cv].macro_f1.mean(), external[external.method == ext].macro_f1.iloc[0])
            for name, cv, ext in (("PCA", "PCA (HVG)", "PCA (HVG, fit on D only)"), ("Harmony", "Harmony (PCA)", "Harmony (PCA)"),
                                  ("scVI", "scVI (batch=library)", "scVI (batch=library)"),
                                  ("Geneformer, zero-shot", "Geneformer-10M zero-shot (L512)", "Geneformer-10M zero-shot (L512)"))]
    rows.append(("Geneformer, fine-tuned", *(t[t.method == "Geneformer fine-tuned"].macro_f1.mean() for t in tuned)))
    w, h = 1280, 500
    body = frame(w, h)
    for x, text in ((330, "Donor cross-validation, macro-F1"), (800, "Held-out study S5, macro-F1")):
        body += f'<text x="{x}" y="74" {SERIF} font-style="italic" font-size="23" fill="#e8cb8e">{text}</text><path d="M{x} 92h390" stroke="#cda86a" stroke-opacity=".3"/>'
    for i, (name, *values) in enumerate(rows):
        y = 140 + i * 68
        body += f'<text x="70" y="{y + 6}" {SANS} font-size="18" fill="#f3ebe0">{name}</text>'
        for x, v in zip((330, 800), values):
            body += (f'<rect x="{x}" y="{y - 3}" width="310" height="7" fill="#f3ebe0" fill-opacity=".08"/>'
                     f'<rect x="{x}" y="{y - 3}" width="{310 * v:.1f}" height="7" fill="url(#g)"/>'
                     f'<text x="{x + 390}" y="{y + 6}" text-anchor="end" {SANS} font-size="18" fill="#f3ebe0">{v:.3f}</text>')
    svg("results.svg", w, h, body, "; ".join(f"{n}: {a:.3f} internal, {b:.3f} held out" for n, a, b in rows))


def canvas(width, height):
    plt.rcParams.update({"font.family": "serif", "font.serif": ["Bodoni MT", "Georgia", "DejaVu Serif"], "text.color": INK,
                         "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": "#6d5a44",
                         "figure.facecolor": NIGHT, "axes.facecolor": NIGHT, "savefig.facecolor": NIGHT})
    return plt.figure(figsize=(width, height), dpi=160)


def save(fig, name):
    fig.add_artist(plt.Rectangle((.006, .01), .988, .98, fill=False, ec=GOLD, alpha=.35, lw=.8, transform=fig.transFigure))
    fig.savefig(OUT / "figures" / name)
    plt.close(fig)


def constellation():
    """Every one of the cells, in the four published layouts, by lineage and by study."""
    meta, xyz, codes = atlas()
    order = np.random.default_rng(7).permutation(codes.shape[1])
    fig = canvas(12, 6.9)
    grid = fig.add_gridspec(2, 4, left=.02, right=.98, top=.91, bottom=.13, wspace=.02, hspace=.02)
    names = {"pca": "PCA", "harmony": "Harmony", "scvi": "scVI", "gf": "Geneformer, zero-shot"}
    for row, palette in enumerate((COLOURS, STUDY)):
        for col, key in enumerate(meta["layouts"]):
            ax = fig.add_subplot(grid[row, col])
            p = xyz[col][order]
            ax.scatter(p[:, 0], p[:, 1], s=.35, c=np.array(palette)[codes[row][order]], alpha=.7, lw=0)
            ax.set_aspect("equal", adjustable="datalim")
            ax.axis("off")
            if not row:
                ax.set_title(names[key], fontsize=15, style="italic", color=GOLD)
    for y, labels, palette in ((.082, [LABELS[x] for x in meta["lineages"]], COLOURS), (.038, meta["studies"], STUDY)):
        keys = [plt.Line2D([], [], marker="o", ls="", ms=5, mfc=c, mec=c, label=t) for t, c in zip(labels, palette)]
        fig.legend(handles=keys, loc="center", bbox_to_anchor=(.5, y), ncol=len(keys), frameon=False, fontsize=9.5, handletextpad=.2, columnspacing=1.2)
    save(fig, "constellation.png")


def generalisation():
    """Held-out score per study, and held-out S5 score against the number of training donors."""
    loso = pd.read_csv(ROOT / "results/loso_per_study.csv").query("label == 'lineage'")
    curve = pd.read_csv(ROOT / "results/learning_curve_donors.csv")
    fig = canvas(12, 4.6)
    left, right = fig.subplots(1, 2, gridspec_kw={"width_ratios": [1.15, 1]})
    fig.subplots_adjust(left=.15, right=.97, top=.86, bottom=.14, wspace=.2)
    methods = {"PCA (HVG)": "PCA", "Harmony (PCA)": "Harmony", "scVI (batch=library)": "scVI",
               "Geneformer-10M zero-shot (L512)": "Geneformer", "Geneformer + Harmony": "Geneformer + Harmony"}
    table = loso.pivot(index="method", columns="heldout", values="macro_f1").loc[list(methods)]
    foil = LinearSegmentedColormap.from_list("foil", ["#1d0f22", "#5c1d3a", "#a9743f", "#ffe6ac"])
    left.imshow(table.values, cmap=foil, vmin=.4, vmax=1, aspect="auto")
    left.set_xticks(range(table.shape[1]), table.columns)
    left.set_yticks(range(len(methods)), methods.values())
    left.tick_params(length=0)
    for (i, j), v in np.ndenumerate(table.values):
        left.text(j, i, f"{v:.3f}", ha="center", va="center", fontsize=10, color=NIGHT if v > .8 else INK)
    left.set_title("Macro-F1 with one study left out", fontsize=14, style="italic", color=GOLD)
    for key, name, colour in (("Harmony (PCA)", "Harmony", "#e8cb8e"), ("Geneformer-10M zero-shot (L512)", "Geneformer, zero-shot", "#e06b86")):
        g = curve[curve.method == key].groupby("n_donors").macro_f1.agg(["mean", "min", "max"])
        right.fill_between(g.index, g["min"], g["max"], color=colour, alpha=.16, lw=0)
        right.plot(g.index, g["mean"], color=colour, marker="D", ms=4.5, label=name)
    right.set_xticks(sorted(curve.n_donors.unique()))
    right.set_xlabel("Training donors")
    right.grid(axis="y", color=GOLD, alpha=.14)
    right.spines[["top", "right"]].set_visible(False)
    right.legend(frameon=False, loc="lower right")
    right.set_title("Macro-F1 on the held-out study S5", fontsize=14, style="italic", color=GOLD)
    save(fig, "generalisation.png")


if __name__ == "__main__":
    (OUT / "figures").mkdir(parents=True, exist_ok=True)
    banner()
    stats()
    divider()
    pipeline()
    results()
    constellation()
    generalisation()
