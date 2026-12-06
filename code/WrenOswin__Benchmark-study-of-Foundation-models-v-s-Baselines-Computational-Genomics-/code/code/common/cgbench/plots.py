"""Shared figure style for the evaluation tasks (code/Tasks/tasks.ipynb).

Encoding used in every figure:

* **colour = model.** The six foundation models get the six categorical colours (fixed order);
  the four baselines are shades of grey, so "coloured vs grey" also reads as "FM vs baseline".
* **fill = version** of a foundation model: solid = as-is (zero-shot), light = PCA-50,
  light + hatched = PCA-50 + Harmony.
* sequential colour = rank or score (darker = better), one hue per context.

Main figures show the 10 models as-is (``core``); ``version_panel`` shows each FM's three
versions side by side, with the baselines as reference lines (the Harmony extended study).
``scib_table`` draws the scIB-style summary table (Luecken et al. 2022, Fig. 3a).
"""
from __future__ import annotations

import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Circle, FancyBboxPatch, Patch, Rectangle

FM_ORDER = ["scimilarity", "scgpt", "geneformer", "uce", "transcriptformer", "tahoe_x1"]
BASELINE_ORDER = ["hvg_pca", "hvg_pca_harmony", "scvi", "scdreamer"]
MODEL_ORDER = BASELINE_ORDER + FM_ORDER

COLORS = {  # categorical slots 1-6 (validated: adjacent CVD ΔE >= 9.1, normal-vision >= 19.6)
    "scimilarity": "#2a78d6", "scgpt": "#eb6834", "geneformer": "#1baf7a", "uce": "#eda100",
    "transcriptformer": "#e87ba4", "tahoe_x1": "#008300",
    # baselines: neutral greys, darkest = the batch-aware deep models
    "hvg_pca": "#b4b3ad", "hvg_pca_harmony": "#8a8984", "scvi": "#62615c", "scdreamer": "#3b3a37",
}
NAMES = {"scimilarity": "SCimilarity", "scgpt": "scGPT", "geneformer": "Geneformer", "uce": "UCE",
         "transcriptformer": "TranscriptFormer", "tahoe_x1": "Tahoe-X1", "hvg_pca": "HVG+PCA",
         "hvg_pca_harmony": "HVG+PCA+Harmony", "scvi": "scVI", "scdreamer": "scDREAMER"}

INK, INK_2, INK_3 = "#0b0b0b", "#52514e", "#8a8984"
GRID, ROW_SHADE = "#e4e3df", "#f2f1ee"
RAMPS = {  # light -> dark, one hue each
    "overall": ["#e6f0fd", "#9ec5f4", "#3987e5", "#1c5cab", "#0d366b"],
    "batch": ["#ece9fb", "#b8aff0", "#7b6be0", "#4a3aa7", "#2a1f6e"],
    "bio": ["#fde8f0", "#f2aecb", "#e0679a", "#b03a6e", "#6e1c42"],
    "seq": ["#f4f8fe", "#b7d3f6", "#5598e7", "#1c5cab", "#0d366b"],
    # diverging: red = baseline better, grey = tie, blue = foundation model better
    "div": ["#a8302f", "#e34948", "#f0a3a2", "#f0efec", "#9ec5f4", "#2a78d6", "#1c5cab"],
}


def style() -> None:
    """Quiet axes: no top/right spines, light grid behind the data, readable ticks."""
    plt.rcParams.update({
        "figure.dpi": 110, "savefig.dpi": 150, "savefig.bbox": "tight",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": INK_3, "axes.labelcolor": INK_2, "axes.titlecolor": INK,
        "axes.titlesize": 10, "axes.labelsize": 9, "axes.grid": True, "axes.axisbelow": True,
        "grid.color": GRID, "grid.linewidth": 0.6,
        "xtick.color": INK_2, "ytick.color": INK_2, "xtick.labelsize": 8, "ytick.labelsize": 8,
        "legend.fontsize": 8, "legend.frameon": False, "font.size": 9,
    })


def cmap(name: str):
    return mcolors.LinearSegmentedColormap.from_list(name, RAMPS[name])


# -- names, colours, versions ------------------------------------------------------------------
def version_kind(version: str) -> str:
    v = str(version)
    if v.endswith("+harmony"):
        return "harmony"
    if v.startswith("pca"):
        return "pca"
    return v  # "as-is", "pca50", ...


def version_label(version: str) -> str:
    k = version_kind(version)
    n = "".join(ch for ch in str(version).split("+")[0] if ch.isdigit())
    return {"harmony": f"PCA-{n} + Harmony", "pca": f"PCA-{n}"}.get(k, str(version))


def label(model: str, version: str = "as-is") -> str:
    base = NAMES.get(model, model)
    return base if version_kind(version) == "as-is" else f"{base} · {version_label(version)}"


def color(model: str) -> str:
    return COLORS.get(model, INK_3)


def tint(c: str, amount: float) -> tuple:
    """Mix a colour with white (amount 0 = colour, 1 = white)."""
    r, g, b = mcolors.to_rgb(c)
    return (r + (1 - r) * amount, g + (1 - g) * amount, b + (1 - b) * amount)


def bar_style(model: str, version: str = "as-is") -> dict:
    c = color(model)
    k = version_kind(version)
    if k == "pca":
        return {"color": tint(c, 0.55), "edgecolor": c, "linewidth": 0.8}
    if k == "harmony":
        return {"color": tint(c, 0.8), "edgecolor": c, "linewidth": 0.8, "hatch": "////"}
    return {"color": c, "edgecolor": c, "linewidth": 0.8}


def version_legend(ax, loc=None, n_pcs: int = 50, **kw):
    """Legend for the fill encoding (neutral colour), placed once under the whole figure
    so it never covers data (``loc`` is ignored; kept for old calls)."""
    h = [Patch(**bar_style("_", "as-is"), label="as-is (zero-shot)"),
         Patch(**bar_style("_", f"pca{n_pcs}"), label=f"PCA-{n_pcs}"),
         Patch(**bar_style("_", f"pca{n_pcs}+harmony"), label=f"PCA-{n_pcs} + Harmony")]
    for p in h:
        p.set_edgecolor(INK_2)
        if p.get_hatch() is None:
            p.set_facecolor(INK_2 if p.get_label().startswith("as-is") else tint(INK_2, 0.55))
        else:
            p.set_facecolor(tint(INK_2, 0.8))
    return ax.figure.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=3, **kw)


def spread(values, min_gap: float):
    """Label positions near ``values`` but at least ``min_gap`` apart (keeps the input order)."""
    v = np.asarray(values, dtype=float)
    order = np.argsort(v)
    pos = v[order].copy()
    for i in range(1, len(pos)):
        pos[i] = max(pos[i], pos[i - 1] + min_gap)
    shift = (pos - v[order]).mean() / 2       # re-centre the block a little
    pos -= min(shift, (pos - v[order]).max())
    for i in range(1, len(pos)):
        pos[i] = max(pos[i], pos[i - 1] + min_gap)
    out = np.empty_like(pos)
    out[order] = pos
    return out


def label_hlines(ax, values, names, x, min_frac: float = 0.055, **kw):
    """Text labels for horizontal reference lines, nudged apart so they don't overlap, on a white
    background so the lines don't run through them."""
    lo, hi = ax.get_ylim()
    fs = kw.pop("fontsize", 7)
    for y, t in zip(spread(values, min_frac * (hi - lo)), names):
        ax.text(x, y, t, va="center", fontsize=fs, color=INK_2, zorder=5,
                bbox={"boxstyle": "round,pad=0.15", "fc": "white", "ec": "none"}, **kw)


def model_legend(ax, models, loc="best", **kw):
    h = [Patch(color=color(m), label=NAMES.get(m, m)) for m in MODEL_ORDER if m in set(models)]
    return ax.legend(handles=h, loc=loc, **kw)


VERSION_ORDER = {"as-is": 0, "pca": 1, "harmony": 2}


def group_order(df: pd.DataFrame) -> pd.DataFrame:
    """Rows grouped by model: the baselines first, then each FM with its versions
    (as-is, PCA-50, PCA-50 + Harmony) next to each other."""
    key_m = df.model.map(lambda m: MODEL_ORDER.index(m) if m in MODEL_ORDER else len(MODEL_ORDER))
    key_v = df.version.map(lambda v: VERSION_ORDER.get(version_kind(v), 3))
    return df.assign(_m=key_m, _v=key_v).sort_values(["_m", "_v"]).drop(columns=["_m", "_v"])


def supp_dir(figures_dir):
    """Folder for supplementary figures (kept out of the main figure list)."""
    d = figures_dir / "supplementary"
    d.mkdir(parents=True, exist_ok=True)
    return d


def best_baseline(d: pd.DataFrame, value: str, higher_better: bool = True):
    """(model, value) of the best baseline as-is in ``d``, or (None, nan)."""
    b = d[(d.kind == "baseline") & (d.version.map(version_kind) == "as-is")].dropna(subset=[value])
    if not len(b):
        return None, np.nan
    r = b.loc[b[value].idxmax() if higher_better else b[value].idxmin()]
    return r.model, float(r[value])


def core(df: pd.DataFrame) -> pd.DataFrame:
    """Rows of the 10 models as-is."""
    return df[df.version.map(version_kind) == "as-is"]


# -- bar charts --------------------------------------------------------------------------------
def ranked_bars(ax, d: pd.DataFrame, value: str, err: str | None = None, higher_better: bool = True,
                xlabel: str | None = None, title: str | None = None, show_values: bool = True,
                xlim: tuple | None = None, order: str = "group", baseline_line: bool = True):
    """Horizontal bars coloured/filled by model and version, with the value and its rank (#1 = best).
    ``order="group"``: fixed model order (baselines, then FMs) top to bottom; ``"score"``: best at the top."""
    d = d.dropna(subset=[value]).copy()
    d["_rank"] = d[value].rank(ascending=not higher_better, method="min")
    d = group_order(d).iloc[::-1] if order == "group" else d.sort_values(value, ascending=higher_better)
    y = np.arange(len(d))
    for yi, (_, r) in zip(y, d.iterrows()):
        e = r[err] if err and err in d and pd.notna(r[err]) else None
        if e is not None and 0 <= r[value] <= 1:   # bounded scores: keep the error bar inside [0, 1]
            e = [[min(e, r[value])], [min(e, 1 - r[value])]]
        ax.barh(yi, r[value], height=0.72, xerr=e, error_kw={"ecolor": INK_2, "elinewidth": 0.8,
                                                              "capsize": 2}, **bar_style(r.model, r.version))
        if show_values:
            x_txt = r[value] + (e[1][0] if isinstance(e, list) else (e or 0))
            ax.text(x_txt, yi, f" {r[value]:.2f}  #{int(r._rank)}", va="center", ha="left", fontsize=7, zorder=5,
                    color=INK if r._rank <= 3 else INK_2, weight="bold" if r._rank <= 3 else "normal",
                    bbox={"boxstyle": "round,pad=0.1", "fc": "white", "ec": "none", "alpha": 0.85})
    ax.set_yticks(y, [label(m, v) for m, v in zip(d.model, d.version)])
    ax.grid(axis="y", visible=False)
    if order == "group":
        _kind_separator(ax, d.kind.tolist())
    if baseline_line:   # dashed line at the best baseline: FM bars past it beat every baseline
        bm, bv = best_baseline(d, value, higher_better)
        if bm is not None:
            ax.axvline(bv, color=INK, ls=(0, (3, 2)), lw=1, zorder=4)
            ax.text(bv, len(d) - 0.35, " best baseline", fontsize=6.5, color=INK,
                    va="bottom", ha="left" if higher_better else "right")
    if xlim:
        ax.set_xlim(*xlim)
    else:
        hi = (d[value] + (d[err].fillna(0) if err and err in d else 0)).max()
        ax.set_xlim(min(0, d[value].min()), hi * 1.2 if hi > 0 else 1)
    if xlabel:
        ax.set_xlabel(xlabel)
    if title:
        ax.set_title(title)
    return ax


def _kind_separator(ax, kinds):
    """Thin line between the baseline rows and the FM rows (rows drawn bottom-up at y = 0, 1, ...)."""
    for i in range(1, len(kinds)):
        if kinds[i] != kinds[i - 1]:
            ax.axhline(i - 0.5, color=INK_3, lw=0.8)


def version_panel(ax, d: pd.DataFrame, value: str, err: str | None = None, ylabel: str | None = None,
                  title: str | None = None, baselines: bool = True, n_pcs: int = 50):
    """Each FM's as-is / PCA-50 / PCA-50 + Harmony side by side; baselines as dotted lines."""
    fms = [m for m in FM_ORDER if m in set(d.model)]
    order = ["as-is", "pca", "harmony"]
    w = 0.26
    for i, m in enumerate(fms):
        g = d[d.model == m]
        for j, k in enumerate(order):
            r = g[g.version.map(version_kind) == k]
            if not len(r) or pd.isna(r[value].iloc[0]):
                continue
            r = r.iloc[0]
            e = r[err] if err and err in g and pd.notna(r[err]) else None
            ax.bar(i + (j - 1) * w, r[value], width=w * 0.92, yerr=e,
                   error_kw={"ecolor": INK_2, "elinewidth": 0.8, "capsize": 2}, **bar_style(m, r.version))
    if baselines:
        b = d[(d.kind == "baseline") & (d.version.map(version_kind) == "as-is")].dropna(subset=[value])
        for _, r in b.iterrows():
            ax.axhline(r[value], ls=(0, (2, 2)), lw=1, color=color(r.model), zorder=1)
        ax.set_xlim(-0.6, len(fms) + 1.2)
        ax.autoscale_view()
        label_hlines(ax, b[value].tolist(), [NAMES.get(m, m) for m in b.model], len(fms) - 0.4)
    ax.set_xticks(range(len(fms)), [NAMES[m] for m in fms], rotation=30, ha="right")
    ax.set_xlim(-0.6, len(fms) + 1.2)
    ax.grid(axis="x", visible=False)
    if ylabel:
        ax.set_ylabel(ylabel)
    if title:
        ax.set_title(title)
    return ax


def dumbbell(ax, d: pd.DataFrame, a: str, b: str, a_label: str, b_label: str, xlabel: str | None = None,
             title: str | None = None, sort_by: str | None = None):
    """Two values per row joined by a line: hollow marker = ``a``, filled marker = ``b``.
    Rows in the fixed model order (baselines at the top), or sorted by ``sort_by``."""
    d = d.dropna(subset=[a, b])
    d = d.sort_values(sort_by) if sort_by else group_order(d).iloc[::-1]
    y = np.arange(len(d))
    for yi, (_, r) in zip(y, d.iterrows()):
        c = color(r.model)
        ax.plot([r[a], r[b]], [yi, yi], color=c, lw=2, alpha=0.6, zorder=2)
        ax.scatter([r[a]], [yi], s=46, facecolor="white", edgecolor=c, linewidth=1.6, zorder=3)
        ax.scatter([r[b]], [yi], s=46, color=c, edgecolor="white", linewidth=1.2, zorder=4)
    ax.set_yticks(y, [label(m, v) for m, v in zip(d.model, d.version)])
    ax.grid(axis="y", visible=False)
    if not sort_by:
        _kind_separator(ax, d.kind.tolist())
    h = [plt.Line2D([], [], ls="", marker="o", markerfacecolor="white", markeredgecolor=INK_2, label=a_label),
         plt.Line2D([], [], ls="", marker="o", color=INK_2, label=b_label)]
    ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2)
    if xlabel:
        ax.set_xlabel(xlabel)
    if title:
        ax.set_title(title)
    return ax


def ink_on(c) -> str:
    """Black or white text, whichever reads better on background ``c``."""
    r, g, b = mcolors.to_rgb(c)
    lum = 0.2126 * r + 0.7152 * g + 0.0722 * b
    return INK if lum > 0.5 else "white"


def heatmap(ax, mat: pd.DataFrame, ramp: str = "seq", vmin=None, vmax=None, fmt: str = "{:.2f}",
            annotate: bool = True, colour_values: pd.DataFrame | None = None, fontsize: float = 7):
    """Annotated heatmap; colour from ``colour_values`` (default: the values themselves)."""
    cv = mat if colour_values is None else colour_values
    cm = cmap(ramp)
    im = ax.imshow(cv.to_numpy(dtype=float), cmap=cm, vmin=vmin, vmax=vmax, aspect="auto")
    ax.set_xticks(range(mat.shape[1]), mat.columns, rotation=40, ha="right")
    ax.set_yticks(range(mat.shape[0]), mat.index)
    ax.grid(False)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    if annotate:
        norm = im.norm
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                v = mat.iat[i, j]
                if pd.isna(v):
                    continue
                bg = cm(norm(cv.iat[i, j])) if pd.notna(cv.iat[i, j]) else "white"
                ax.text(j, i, fmt.format(v), ha="center", va="center", fontsize=fontsize, color=ink_on(bg))
    return im


# -- scIB-style tables -------------------------------------------------------------------------
GROUP_RAMPS = ["overall", "batch", "bio", "seq"]


def col(key: str, label: str | None = None, higher_better: bool = True, size: str = "raw") -> dict:
    """One table column: ``key`` in the data, its header ``label``, direction, and how circle/bar size
    is derived: ``"raw"`` = the score itself (0-1), ``"relative"`` = position within the column's range."""
    return {"key": key, "label": label or key, "higher_better": higher_better, "size": size}


def group(name: str, circles=(), bar: dict | None = None, ramp: str | None = None) -> dict:
    """A coloured header band: an optional summary bar followed by one circle per column."""
    return {"name": name, "circles": list(circles), "bar": bar, "ramp": ramp}


def bench_table(d: pd.DataFrame, groups, title: str = "", path=None, footnote: str = "",
                rank_by: dict | str = "mean_rank", order: str = "group", show_version: bool | None = None,
                show_batch_label: bool = True, baseline_tick: bool = True):
    """scIB-style table (Luecken et al. 2022, Fig. 3a) for any task.

    ``d``: one row per embedding with columns model, version, kind, uses_batch and the score columns.
    ``groups``: from :func:`group`; each draws a header band, an optional bar (with its value) and circles.
    Circle area and bar length = the score (``size="raw"``) or its position in the column's range
    (``"relative"``); colour = rank in the column (darker = better). ``rank_by``: a :func:`col`
    (rank by that column) or ``"mean_rank"`` (rank by the mean rank over every circle and bar).
    With ``baseline_tick``, every bar gets a thin black tick at the best baseline's value: an FM bar
    reaching past it beats all baselines."""
    d = d.copy().reset_index(drop=True)
    n = len(d)
    allcols = [c for g in groups for c in ([g["bar"]] if g["bar"] else []) + g["circles"]]

    def good(c):   # score oriented so that higher = better
        v = d[c["key"]].astype(float)
        return v if c["higher_better"] else -v

    def rank_t(c):   # 1 for the best row, 0 for the worst
        r = good(c).rank(ascending=False, method="min")
        return 1 - (r - 1) / max(n - 1, 1)

    def size(c, v):
        if c["size"] == "raw":
            return float(np.clip(v if c["higher_better"] else 1 - v, 0, 1))
        g = good(c)
        lo, hi = g.min(), g.max()
        x = ((v if c["higher_better"] else -v) - lo) / (hi - lo) if hi > lo else 1.0
        return float(0.12 + 0.88 * np.clip(x, 0, 1))

    if isinstance(rank_by, dict):
        d["_rank"] = good(rank_by).rank(ascending=False, method="min")
        rank_label = f"Rank ({rank_by['label']})"
    else:
        mr = pd.concat([good(c).rank(ascending=False) for c in allcols], axis=1).mean(axis=1)
        d["_rank"] = mr.rank(method="min")
        rank_label = "Rank (mean rank)"
    d = (group_order(d) if order == "group" else d.sort_values("_rank")).reset_index(drop=True)
    shade = (d.model != d.model.shift()).cumsum() if order == "group" else pd.Series(range(n))
    if show_version is None:
        show_version = bool((d.version.map(version_kind) != "as-is").any())
    base_rows = (d.kind == "baseline") & d.version.map(lambda v: version_kind(v) == "as-is")

    # layout (1 unit = one circle column)
    x = 0.0
    x_name = x
    x += 6.2
    x_type = x
    x += 2.1
    x_ver = x
    if show_version:
        x += 4.7
    x_lab = x
    if show_batch_label:
        x += 1.6
    x_rank = x + 0.3
    x += 1.5
    bar_w, txt_w = 2.0, 1.05
    layout = []
    for g in groups:
        x0 = x
        xb = None
        if g["bar"]:
            xb = x
            x += bar_w + txt_w + 0.5
        xc = []
        for _ in g["circles"]:
            xc.append(x + 0.5)
            x += 1.0
        layout.append((x0, xb, xc, x))
        x += 0.6
    x_end = x - 0.4
    x_leg = x_end + 0.8
    top, bottom = 3.0, 6.0
    width = x_leg + 5.6
    unit = 0.30
    fig = plt.figure(figsize=(width * unit, (n + top + bottom) * unit))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(-0.3, width - 0.3)
    ax.set_ylim(-(n + bottom), top)
    ax.set_aspect("equal")
    ax.axis("off")

    def band(x0, x1, text, c):
        """Rounded header; the text shrinks, then wraps onto two lines, to fit the band."""
        import textwrap
        w = x1 - x0 - 0.5
        fs, lines = 9, [text]
        if len(text) > w * 3.3:
            fs = 7.5
            if len(text) > w * 4.0:
                lines = textwrap.wrap(text, max(int(w * 4.0), 6))
                if len(lines) > 2:   # still too long: smaller font, wider lines
                    fs = 6.5
                    lines = textwrap.wrap(text, max(int(w * 4.6), 6))[:2]
        h = 0.9 if len(lines) == 1 else 1.25
        ax.add_patch(FancyBboxPatch((x0, 0.55), x1 - x0, h, boxstyle="round,pad=0,rounding_size=0.45",
                                    color=c, lw=0))
        ax.text((x0 + x1) / 2, 0.55 + h / 2, "\n".join(lines), ha="center", va="center", fontsize=fs,
                color="white", weight="bold", linespacing=1.0)

    band(x_name - 0.2, x_rank + 0.7, "Embedding", INK)
    ramps = []
    for k, (g, (x0, xb, xc, x1)) in enumerate(zip(groups, layout)):
        ramp = g["ramp"] or GROUP_RAMPS[k % len(GROUP_RAMPS)]
        ramps.append(ramp)
        band(x0 - 0.2, x1 - 0.1, g["name"], RAMPS[ramp][3])
    if title:
        ax.text(x_name, 2.6, title, fontsize=11, weight="bold", color=INK, va="center")

    cms = {r: cmap(r) for r in set(ramps)}
    ticks = {}
    for g in groups:
        c = g["bar"]
        if c and baseline_tick and base_rows.any():
            b = d.loc[base_rows, c["key"]].dropna()
            if len(b):
                bv = b.max() if c["higher_better"] else b.min()
                ticks[c["key"]] = size(c, bv)
    for i, r in d.iterrows():
        y = -i - 0.5
        if shade[i] % 2 == 1:
            ax.add_patch(Rectangle((x_name - 0.2, y - 0.5), x_end - x_name + 0.2, 1.0, color=ROW_SHADE, lw=0))
        if order == "group" and i > 0 and d.kind[i] != d.kind[i - 1]:
            ax.plot([x_name - 0.2, x_end], [y + 0.5, y + 0.5], color=INK_3, lw=1.2)
        ax.add_patch(Rectangle((x_name, y - 0.28), 0.56, 0.56, color=color(r.model), lw=0))
        ax.text(x_name + 0.8, y, NAMES.get(r.model, r.model), va="center", fontsize=8.5, color=INK)
        ax.text(x_type, y, "FM" if r.kind == "foundation" else "baseline", va="center", fontsize=8, color=INK_2)
        if show_version:
            ax.text(x_ver, y, version_label(r.version), va="center", fontsize=8, color=INK_2)
        if show_batch_label:
            ub = bool(r.uses_batch)
            ax.text(x_lab + 0.4, y, "+" if ub else "−", va="center", ha="center", fontsize=10,
                    color=INK if ub else INK_3)
        ax.text(x_rank, y, f"{int(r['_rank'])}", va="center", ha="center", fontsize=8, color=INK,
                weight="bold" if r["_rank"] <= 3 else "normal")
        for g, (x0, xb, xc, _), ramp in zip(groups, layout, ramps):
            c = g["bar"]
            if c is not None and pd.notna(r[c["key"]]):
                v = float(r[c["key"]])
                ax.add_patch(Rectangle((xb, y - 0.32), bar_w * size(c, v), 0.64,
                                       color=cms[ramp](0.15 + 0.85 * rank_t(c)[i]), lw=0))
                ax.add_patch(Rectangle((xb, y - 0.32), bar_w, 0.64, fill=False, ec=GRID, lw=0.6))
                if c["key"] in ticks:
                    xt = xb + bar_w * ticks[c["key"]]
                    ax.plot([xt, xt], [y - 0.42, y + 0.42], color=INK, lw=1.1, solid_capstyle="butt", zorder=4)
                ax.text(xb + bar_w + 0.12, y, f"{v:.2f}", va="center", fontsize=7.5, color=INK_2)
            for xx, cc in zip(xc, g["circles"]):
                v = r.get(cc["key"], np.nan)
                if pd.isna(v):
                    continue
                ax.add_patch(Circle((xx, y), 0.46 * np.sqrt(size(cc, float(v))),
                                    color=cms[ramp](0.15 + 0.85 * rank_t(cc)[i]), lw=0))

    yl = -n - 0.25
    labels = [(x_name + 0.8, "Name", "left"), (x_type, "Type", "left")]
    if show_version:
        labels.append((x_ver, "Version", "left"))
    if show_batch_label:
        labels.append((x_lab + 0.4, "Batch label", "center"))
    labels.append((x_rank, rank_label, "center"))
    for g, (x0, xb, xc, _) in zip(groups, layout):
        if g["bar"]:
            labels.append((xb + bar_w / 2, g["bar"]["label"], "center"))
        labels += [(xx, cc["label"], "center") for xx, cc in zip(xc, g["circles"])]
    for xx, t, ha in labels:
        ax.text(xx, yl, t, rotation=90, ha=ha, va="top", fontsize=8, color=INK_2)

    # legend
    yy = -0.2
    if any(c["size"] == "raw" for g in groups for c in g["circles"]):
        ax.text(x_leg, yy, "Score", fontsize=8.5, weight="bold", color=INK, va="top")
        for j, s in enumerate([0.25, 0.5, 0.75, 1.0]):
            ax.add_patch(Circle((x_leg + 0.5 + j * 1.05, yy - 1.4), 0.46 * np.sqrt(s), color=INK_3, lw=0))
            ax.text(x_leg + 0.5 + j * 1.05, yy - 2.2, f"{s:g}", ha="center", va="top", fontsize=7, color=INK_2)
        yy -= 3.4
    ax.text(x_leg, yy, "Rank in column", fontsize=8.5, weight="bold", color=INK, va="top")
    for j, rp in enumerate(dict.fromkeys(ramps)):
        for k in range(5):
            ax.add_patch(Rectangle((x_leg + j * 1.2, yy - 1.0 - k * 0.6), 0.9, 0.6,
                                   color=cms[rp](0.15 + 0.85 * (1 - k / 4)), lw=0))
    nr = len(dict.fromkeys(ramps))
    ax.text(x_leg + nr * 1.2 + 0.1, yy - 1.3, "best", fontsize=7, color=INK_2, va="center")
    ax.text(x_leg + nr * 1.2 + 0.1, yy - 3.7, "worst", fontsize=7, color=INK_2, va="center")
    yy -= 4.8
    if ticks:
        ax.plot([x_leg + 0.3, x_leg + 0.3], [yy - 0.15, yy - 0.95], color=INK, lw=1.1)
        ax.text(x_leg + 0.7, yy - 0.55, "best baseline", fontsize=7.5, color=INK_2, va="center")
        yy -= 1.6
    if show_batch_label:
        ax.text(x_leg, yy, "Batch label", fontsize=8.5, weight="bold", color=INK, va="top")
        ax.text(x_leg, yy - 1.0, "+  used", fontsize=7.5, color=INK_2, va="top")
        ax.text(x_leg, yy - 1.8, "−  not used", fontsize=7.5, color=INK_2, va="top")
    note = footnote or ""
    rel = [c["label"] for c in allcols if c["size"] == "relative"]
    std = ("Circle area / bar length = the score" + (" (relative to the column's range where marked ‡)" if rel else "")
           + "; colour = rank in the column, darker = better.")
    ax.text(x_name, -n - bottom + 0.4, (note + "\n" if note else "") + std, fontsize=7.5, color=INK_2, va="bottom")
    if path is not None:
        fig.savefig(path)
    return fig


def scib_table(wide: pd.DataFrame, batch_metrics, bio_metrics, title: str = "", path=None,
               bio_weight: float = 0.6, order: str = "group"):
    """The scIB batch-integration table: overall bar; batch-correction and cell-type-conservation
    bars with one circle per metric; rows ranked by the overall score."""
    groups = [group("Overall", bar=col("Overall", "Overall score"), ramp="overall"),
              group("Batch correction", [col(m) for m in batch_metrics], bar=col("Batch correction", "Batch score"),
                    ramp="batch"),
              group("Cell-type conservation", [col(m) for m in bio_metrics],
                    bar=col("Cell-type conservation", "Cell-type score"), ramp="bio")]
    return bench_table(wide, groups, title=title, path=path, rank_by=col("Overall", "overall"), order=order,
                       footnote=f"Overall = {bio_weight:g} × cell-type conservation + {1 - bio_weight:g} × batch correction.")


# -- one metric, one panel per dataset + the mean ----------------------------------------------
SHORT_DS = {"hao-pbmc": "hao-pbmc", "heart-atlas": "heart-atlas", "immune-all-human": "immune-all-human"}


def count_titles(d: pd.DataFrame, singular: str, plural: str, count: str = "count",
                 panel_col: str = "dataset") -> dict:
    """Panel titles with the number of runs behind each error bar, e.g. "heart-atlas · 3 donor splits"."""
    k = d.groupby(panel_col)[count].max()
    return {p: f"{p} · {int(n)} {singular if int(n) == 1 else plural}" for p, n in k.items()}


def dataset_panels(d: pd.DataFrame, value: str, err: str | None, datasets, title: str, xlabel: str,
                   path=None, xlim=(0, 1.18), chance: float | None = None, footnote: str = "",
                   panel_col: str = "dataset", panel_titles: dict | None = None, mean_title: str | None = None):
    """Horizontal bars of the 10 models: one panel per dataset (error bars = ``err``) and a last panel
    with the mean over the datasets. Same row order in every panel (baselines, then FMs), model
    names only on the first panel, dashed line = the best baseline, value and rank on each bar.

    ``d``: one row per (panel, variant) with columns ``panel_col`` (default "dataset"), variant, model,
    version, kind, ``value`` and optionally ``err``. ``datasets`` = the panel values in order (datasets,
    or e.g. directions / label levels with ``panel_col``)."""
    d = core(d)
    dsets = [ds for ds in datasets if (d[panel_col] == ds).any()]
    titles = panel_titles or {}
    panels = [(titles.get(ds, ds), d[d[panel_col] == ds]) for ds in dsets]
    if len(dsets) > 1:   # mean over the panels, only for models scored in all of them
        m = d.groupby(["variant", "model", "version", "kind"])[value].agg(["mean", "count"]).reset_index()
        m = m[m["count"] == len(dsets)].rename(columns={"mean": value})
        panels.append((mean_title or f"mean of {len(dsets)} datasets", m))
    n = len(panels)
    fig, axes = plt.subplots(1, n, figsize=(1.4 + 3.1 * n, 4.3), sharey=True, squeeze=False)
    for k, (name, g) in enumerate(panels):
        ax = axes[0][k]
        e = err if (err and err in g and g[err].notna().any()) else None
        ranked_bars(ax, g, value, e, xlabel=xlabel, title=name, xlim=xlim)
        if chance is not None:
            ax.axvline(chance, color=INK_3, lw=0.8, zorder=0)
        if k:
            ax.tick_params(axis="y", length=0)
        if k == n - 1 and len(dsets) > 1:
            ax.set_facecolor(ROW_SHADE)
    fig.suptitle(title, x=0.01, ha="left", fontsize=11, weight="bold")
    if footnote:
        fig.text(0.01, -0.02, footnote, fontsize=7.5, color=INK_2, va="top")
    fig.tight_layout()
    if path is not None:
        fig.savefig(path)
    return fig
